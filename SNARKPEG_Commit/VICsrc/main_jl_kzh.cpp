#include "prover.hpp"
#include "utils.hpp"
#include "verifier.hpp"

#include <mcl/bls12_381.hpp>
#include <sys/resource.h>
#include <algorithm>
#include <limits>

vector<std::string> output_tb(16, "");

namespace {

constexpr u64 MASK64 = ~0ULL;

struct Options {
    u64 n = 1024;
    u64 d = 128;
    u64 projected_dim = 64;
    u64 seed = 7;
    u64 jl_seed = 7;
    u64 query_index = 0;
    u32 coord_bits = 8;
    u64 radius_squared = 0;
    u32 slack_bits = 48;
    u64 quantization_divisor = 0;
    u32 projected_coord_bits = 8;
    std::string database_path;
    std::string query_path;
    std::string json_log;
};

u64 splitmix64(u64 &x) {
    u64 z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

i64 sample_signed(u64 &state, u32 bits) {
    if (bits == 0) return 0;
    if (bits >= 62) bits = 62;
    u64 span = 1ULL << bits;
    i64 minv = -(i64(1) << (bits - 1));
    return minv + static_cast<i64>(splitmix64(state) % span);
}

int jl_sign(u64 seed, u64 row, u64 col) {
    u64 state = seed ^ 0x4a4c50524f4a4543ULL
              ^ ((row + 1) * 0x9e3779b97f4a7c15ULL)
              ^ ((col + 1) * 0xbf58476d1ce4e5b9ULL);
    u64 raw = splitmix64(state);
    return (raw & 1ULL) ? 1 : -1;
}

F field_from_i64(i64 v) {
    F out;
    out.setStr(std::to_string(v));
    return out;
}

double peak_ram_gib() {
    struct rusage usage {};
    if (getrusage(RUSAGE_SELF, &usage) != 0) return 0.0;
#ifdef __APPLE__
    return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0 * 1024.0);
#else
    return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);
#endif
}

std::map<std::string, std::string> parse_args(int argc, char **argv) {
    std::map<std::string, std::string> args;
    for (int i = 1; i < argc; i += 2) {
        if (i + 1 >= argc) throw std::runtime_error("missing value for " + std::string(argv[i]));
        args[argv[i]] = argv[i + 1];
    }
    return args;
}

Options parse_options(int argc, char **argv) {
    auto a = parse_args(argc, argv);
    Options o;
    if (a.count("--n")) o.n = std::stoull(a["--n"]);
    if (a.count("--dimension")) o.d = std::stoull(a["--dimension"]);
    if (a.count("--projected-dim")) o.projected_dim = std::stoull(a["--projected-dim"]);
    if (a.count("--seed")) o.seed = std::stoull(a["--seed"]);
    o.jl_seed = o.seed;
    if (a.count("--jl-seed")) o.jl_seed = std::stoull(a["--jl-seed"]);
    if (a.count("--query-index")) o.query_index = std::stoull(a["--query-index"]);
    if (a.count("--coord-bits")) o.coord_bits = std::stoul(a["--coord-bits"]);
    if (a.count("--radius-squared")) o.radius_squared = std::stoull(a["--radius-squared"]);
    if (a.count("--slack-bits")) o.slack_bits = std::stoul(a["--slack-bits"]);
    if (a.count("--quantization-divisor")) o.quantization_divisor = std::stoull(a["--quantization-divisor"]);
    if (a.count("--projected-coord-bits")) o.projected_coord_bits = std::stoul(a["--projected-coord-bits"]);
    if (a.count("--database")) o.database_path = a["--database"];
    if (a.count("--query")) o.query_path = a["--query"];
    if (a.count("--json-log")) o.json_log = a["--json-log"];
    if (o.n == 0 || o.d == 0 || o.projected_dim == 0) throw std::runtime_error("n, dimension, and projected-dim must be nonzero");
    if (o.slack_bits == 0 || o.slack_bits > 62) throw std::runtime_error("slack-bits must be in 1..62");
    if (o.radius_squared == 0) throw std::runtime_error("--radius-squared is required");
    if (o.projected_coord_bits < 2 || o.projected_coord_bits > 30)
        throw std::runtime_error("projected-coord-bits must be in 2..30");
    if (o.quantization_divisor > 0) {
        const u64 max_delta = (u64(1) << o.projected_coord_bits) - 1;
        const unsigned __int128 max_distance = static_cast<unsigned __int128>(o.projected_dim) * max_delta * max_delta;
        if (o.slack_bits < 128 && max_distance >= (static_cast<unsigned __int128>(1) << o.slack_bits))
            throw std::runtime_error("slack-bits is too small for signed quantized coordinates");
    }
    if (o.database_path.empty() != o.query_path.empty())
        throw std::runtime_error("--database and --query must be supplied together");
    return o;
}

std::vector<std::vector<i64>> read_vectors(const std::string &path, u64 rows, u64 d) {
    std::ifstream in(path);
    if (!in.is_open()) throw std::runtime_error("cannot open vector file: " + path);
    std::vector<std::vector<i64>> out(rows, std::vector<i64>(d));
    for (u64 i = 0; i < rows; ++i) {
        for (u64 j = 0; j < d; ++j) {
            if (!(in >> out[i][j])) throw std::runtime_error("vector file has too few coordinates: " + path);
        }
    }
    i64 extra = 0;
    if (in >> extra) throw std::runtime_error("vector file has extra coordinates: " + path);
    return out;
}

std::vector<std::vector<i64>> generate_database(const Options &o) {
    std::vector<std::vector<i64>> db(o.n, std::vector<i64>(o.d));
    u64 s = o.seed ^ 0x44425441424c4555ULL;
    for (u64 i = 0; i < o.n; ++i)
        for (u64 j = 0; j < o.d; ++j)
            db[i][j] = sample_signed(s, o.coord_bits);
    return db;
}

std::vector<i64> generate_query(const Options &o) {
    std::vector<i64> q(o.d);
    u64 s = o.seed ^ 0x51554552594d4f44ULL;
    for (u64 skip = 0; skip < o.query_index * o.d; ++skip) {
        (void) sample_signed(s, o.coord_bits);
    }
    for (u64 j = 0; j < o.d; ++j) q[j] = sample_signed(s, o.coord_bits);
    return q;
}

std::vector<i64> project_vector(const std::vector<i64> &v, u64 m, u64 seed) {
    std::vector<i64> out(m, 0);
    for (u64 r = 0; r < m; ++r) {
        long long acc = 0;
        for (u64 c = 0; c < v.size(); ++c) acc += (long long) jl_sign(seed, r, c) * v[c];
        out[r] = acc;
    }
    return out;
}

i64 quantize_value(i64 value, u64 divisor, u32 bits, u64 &clipped) {
    if (divisor == 0) return value;
    const u64 magnitude = static_cast<u64>(value < 0 ? -value : value);
    const u64 rounded_magnitude = (magnitude + divisor / 2) / divisor;
    i64 rounded = value < 0 ? -static_cast<i64>(rounded_magnitude)
                            : static_cast<i64>(rounded_magnitude);
    const i64 low = -(i64(1) << (bits - 1));
    const i64 high = (i64(1) << (bits - 1)) - 1;
    if (rounded < low) { ++clipped; return low; }
    if (rounded > high) { ++clipped; return high; }
    return rounded;
}

void quantize_vector(std::vector<i64> &values, u64 divisor, u32 bits, u64 &clipped) {
    if (divisor == 0) return;
    for (i64 &value : values) value = quantize_value(value, divisor, bits, clipped);
}

u64 transformed_threshold(const Options &o) {
    if (o.quantization_divisor == 0) return o.projected_dim * o.radius_squared;
    const unsigned __int128 numerator = static_cast<unsigned __int128>(o.projected_dim) * o.radius_squared;
    const unsigned __int128 denominator = static_cast<unsigned __int128>(o.quantization_divisor) * o.quantization_divisor;
    const unsigned __int128 rounded = (numerator + denominator / 2) / denominator;
    if (rounded > std::numeric_limits<u64>::max()) throw std::runtime_error("transformed threshold overflows u64");
    return static_cast<u64>(rounded);
}

u64 projected_distance_sq(const std::vector<i64> &a, const std::vector<i64> &b) {
    unsigned long long acc = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        long long diff = a[i] - b[i];
        acc += (unsigned long long) (diff * diff);
    }
    return acc;
}

u32 neg_sc(u32 q_bits, u32 bit) {
    return q_bits + 1 + bit;
}

struct InputLayout {
    u64 db_start;
    u64 query_start;
    u64 threshold_idx;
    u64 one_idx;
    u64 bits_start;
    u64 total;
};

void build_jl_circuit(prover &pr, const Options &o, bool &all_far,
                      u64 &nearest_index, u64 &nearest_distance,
                      u64 &database_clipped, u64 &query_clipped,
                      i64 &database_min, i64 &database_max,
                      i64 &query_min, i64 &query_max) {
    const u32 q_bits = o.slack_bits;
    const u32 sc_one = 0;
    const u32 sc_neg_one = neg_sc(q_bits, 0);
    const u64 nm = o.n * o.projected_dim;
    const InputLayout in{0, nm, nm + o.projected_dim, nm + o.projected_dim + 1,
                         nm + o.projected_dim + 2, nm + o.projected_dim + 2 + o.n * o.slack_bits};

    pr.C.init(q_bits, 6);
    pr.val.assign(6, {});

    initLayer(pr.C.circuit[0], (long) in.total, layerType::INPUT);
    pr.val[0].assign(in.total, F_ZERO);

    auto db = o.database_path.empty() ? generate_database(o) : read_vectors(o.database_path, o.n, o.d);
    auto query = o.query_path.empty() ? generate_query(o) : read_vectors(o.query_path, 1, o.d)[0];
    auto qproj = project_vector(query, o.projected_dim, o.jl_seed);
    quantize_vector(qproj, o.quantization_divisor, o.projected_coord_bits, query_clipped);
    std::vector<std::vector<i64>> dbproj;
    dbproj.reserve(o.n);
    for (const auto &row : db) {
        auto projected = project_vector(row, o.projected_dim, o.jl_seed);
        quantize_vector(projected, o.quantization_divisor, o.projected_coord_bits, database_clipped);
        dbproj.push_back(std::move(projected));
    }
    database_min = database_max = dbproj[0][0];
    for (const auto &row : dbproj) for (i64 value : row) {
        database_min = std::min(database_min, value);
        database_max = std::max(database_max, value);
    }
    query_min = *std::min_element(qproj.begin(), qproj.end());
    query_max = *std::max_element(qproj.begin(), qproj.end());

    for (u64 i = 0; i < o.n; ++i)
        for (u64 j = 0; j < o.projected_dim; ++j)
            pr.val[0][in.db_start + i * o.projected_dim + j] = field_from_i64(dbproj[i][j]);
    for (u64 j = 0; j < o.projected_dim; ++j)
        pr.val[0][in.query_start + j] = field_from_i64(qproj[j]);

    u64 threshold = transformed_threshold(o);
    pr.val[0][in.threshold_idx] = F(threshold);
    pr.val[0][in.one_idx] = F_ONE;

    all_far = true;
    nearest_index = 0;
    nearest_distance = ~0ULL;
    for (u64 i = 0; i < o.n; ++i) {
        u64 dist = projected_distance_sq(dbproj[i], qproj);
        if (dist < nearest_distance) {
            nearest_distance = dist;
            nearest_index = i;
        }
        bool far = dist > threshold;
        all_far = all_far && far;
        u64 slack = far ? (dist - threshold - 1) : 0;
        for (u32 b = 0; b < o.slack_bits; ++b)
            pr.val[0][in.bits_start + i * o.slack_bits + b] = F((slack >> b) & 1ULL);
    }

    initLayer(pr.C.circuit[1], (long) nm, layerType::FCONN);
    pr.val[1].assign(nm, F_ZERO);
    for (u64 i = 0; i < o.n; ++i) {
        for (u64 j = 0; j < o.projected_dim; ++j) {
            u64 g = i * o.projected_dim + j;
            pr.C.circuit[1].uni_gates.emplace_back((u32) g, (u32) (in.db_start + g), 0, sc_one);
            pr.C.circuit[1].uni_gates.emplace_back((u32) g, (u32) (in.query_start + j), 0, sc_neg_one);
            pr.val[1][g] = pr.val[0][in.db_start + g] - pr.val[0][in.query_start + j];
        }
    }

    initLayer(pr.C.circuit[2], (long) nm, layerType::FCONN);
    pr.C.circuit[2].need_phase2 = true;
    pr.val[2].assign(nm, F_ZERO);
    for (u64 g = 0; g < nm; ++g) {
        pr.C.circuit[2].bin_gates.emplace_back((u32) g, (u32) g, (u32) g, sc_one, 1);
        pr.val[2][g] = pr.val[1][g] * pr.val[1][g];
    }

    initLayer(pr.C.circuit[3], (long) o.n, layerType::FCONN);
    pr.val[3].assign(o.n, F_ZERO);
    for (u64 i = 0; i < o.n; ++i) {
        F sum = F_ZERO;
        for (u64 j = 0; j < o.projected_dim; ++j) {
            u64 u = i * o.projected_dim + j;
            pr.C.circuit[3].uni_gates.emplace_back((u32) i, (u32) u, 1, sc_one);
            sum = sum + pr.val[2][u];
        }
        pr.val[3][i] = sum;
    }

    const u64 layer4_size = o.n + o.n * o.slack_bits;
    initLayer(pr.C.circuit[4], (long) layer4_size, layerType::FCONN);
    pr.val[4].assign(layer4_size, F_ZERO);
    for (u64 i = 0; i < o.n; ++i) {
        pr.C.circuit[4].uni_gates.emplace_back((u32) i, (u32) i, 1, sc_one);
        pr.C.circuit[4].uni_gates.emplace_back((u32) i, (u32) in.threshold_idx, 0, sc_neg_one);
        pr.C.circuit[4].uni_gates.emplace_back((u32) i, (u32) in.one_idx, 0, sc_neg_one);
        F residual = pr.val[3][i] - pr.val[0][in.threshold_idx] - F_ONE;
        for (u32 b = 0; b < o.slack_bits; ++b) {
            u64 bit_idx = in.bits_start + i * o.slack_bits + b;
            pr.C.circuit[4].uni_gates.emplace_back((u32) i, (u32) bit_idx, 0, neg_sc(q_bits, b));
            residual = residual - pr.C.two_mul[b] * pr.val[0][bit_idx];

            u64 g = o.n + i * o.slack_bits + b;
            pr.C.circuit[4].uni_gates.emplace_back((u32) g, (u32) bit_idx, 0, sc_one);
            pr.C.circuit[4].uni_gates.emplace_back((u32) g, (u32) in.one_idx, 0, sc_neg_one);
            pr.val[4][g] = pr.val[0][bit_idx] - F_ONE;
        }
        pr.val[4][i] = residual;
    }

    initLayer(pr.C.circuit[5], (long) layer4_size, layerType::FCONN);
    pr.C.circuit[5].need_phase2 = true;
    pr.val[5].assign(layer4_size, F_ZERO);
    for (u64 i = 0; i < o.n; ++i) {
        pr.C.circuit[5].uni_gates.emplace_back((u32) i, (u32) i, 1, sc_one);
        pr.val[5][i] = pr.val[4][i];
        for (u32 b = 0; b < o.slack_bits; ++b) {
            u64 g = o.n + i * o.slack_bits + b;
            u64 bit_input = in.bits_start + i * o.slack_bits + b;
            pr.C.circuit[5].bin_gates.emplace_back((u32) g, (u32) g, (u32) bit_input, sc_one, 2);
            pr.val[5][g] = pr.val[4][g] * pr.val[0][bit_input];
        }
    }

    pr.C.initSubset();
}

void write_json(const Options &o, bool valid, bool all_far, u64 nearest_index, u64 nearest_distance,
                double prover_time, double sumcheck_prover_time,
                double kzh_opening_prover_time, double verifier_time, double proof_kb, double ram_gib,
                u64 database_clipped, u64 query_clipped,
                i64 database_min, i64 database_max, i64 query_min, i64 query_max) {
    if (o.json_log.empty()) return;
    std::ofstream out(o.json_log);
    out << "{"
        << "\"method\":\"jl_kzh\","
        << "\"backend\":\"GKR+KZH\","
        << "\"N\":" << o.n << ","
        << "\"d\":" << o.d << ","
        << "\"projected_dim\":" << o.projected_dim << ","
        << "\"jl_seed\":" << o.jl_seed << ","
        << "\"query_index\":" << o.query_index << ","
        << "\"radius_squared\":" << o.radius_squared << ","
        << "\"projected_radius_squared\":" << transformed_threshold(o) << ","
        << "\"quantization_divisor\":" << o.quantization_divisor << ","
        << "\"projected_coord_bits\":" << o.projected_coord_bits << ","
        << "\"quantization_rounding\":\"nearest_integer_half_away_from_zero\","
        << "\"database_clipped_values\":" << database_clipped << ","
        << "\"query_clipped_values\":" << query_clipped << ","
        << "\"database_coordinate_min\":" << database_min << ","
        << "\"database_coordinate_max\":" << database_max << ","
        << "\"query_coordinate_min\":" << query_min << ","
        << "\"query_coordinate_max\":" << query_max << ","
        << "\"nearest_projected_index\":" << nearest_index << ","
        << "\"nearest_projected_distance_squared\":" << nearest_distance << ","
        << "\"input_source\":\"" << (o.database_path.empty() ? "deterministic_generator" : "external_files") << "\","
        << "\"prover_time_sec\":" << prover_time << ","
        << "\"sumcheck_prover_time_sec\":" << sumcheck_prover_time << ","
        << "\"kzh_opening_prover_time_sec\":" << kzh_opening_prover_time << ","
        << "\"verifier_time_sec\":" << verifier_time << ","
        << "\"proof_size_kb\":" << proof_kb << ","
        << "\"peak_ram_gib\":" << ram_gib << ","
        << "\"proof_valid\":" << (valid ? "true" : "false") << ","
        << "\"all_projected_distances_far\":" << (all_far ? "true" : "false")
        << "}\n";
}

} // namespace

int main(int argc, char **argv) {
    initPairing(mcl::BLS12_381);
    try {
        Options opts = parse_options(argc, argv);
        prover pr;
        bool all_far = false;
        u64 nearest_index = 0;
        u64 nearest_distance = 0;
        u64 database_clipped = 0;
        u64 query_clipped = 0;
        i64 database_min = 0, database_max = 0, query_min = 0, query_max = 0;
        build_jl_circuit(pr, opts, all_far, nearest_index, nearest_distance,
                         database_clipped, query_clipped,
                         database_min, database_max, query_min, query_max);
        verifier vr(&pr, pr.C);
        vr.bindOutputMLE(F_ZERO);
        bool valid = vr.verify();
        double prover_time = std::atof(output_tb[TOT_PT_OUT_ID].c_str());
        double sumcheck_prover_time = std::atof(output_tb[PT_OUT_ID].c_str());
        double kzh_opening_prover_time = std::atof(output_tb[POLY_PT_OUT_ID].c_str());
        double verifier_time = std::atof(output_tb[TOT_VT_OUT_ID].c_str());
        double proof_kb = std::atof(output_tb[TOT_PS_OUT_ID].c_str());
        double ram_gib = peak_ram_gib();

        std::cout << "=== JL-KZH ===\n";
        std::cout << "Parameters:\n";
        std::cout << "  N:                 " << opts.n << "\n";
        std::cout << "  d:                 " << opts.d << "\n";
        std::cout << "  method params:     projected_dim=" << opts.projected_dim
                  << ", jl_seed=" << opts.jl_seed
                  << ", quantization_divisor=" << opts.quantization_divisor
                  << ", projected_coord_bits=" << opts.projected_coord_bits
                  << ", slack_bits=" << opts.slack_bits
                  << ", query_index=" << opts.query_index << "\n";
        std::cout << "  radius squared:    " << opts.radius_squared << "\n\n";
        std::cout << "Performance:\n";
        std::cout << "  Prover time:       " << prover_time << " s\n";
        std::cout << "  Peak RAM:          " << ram_gib << " GiB\n";
        std::cout << "  Proof size:        " << proof_kb << " KB\n";
        std::cout << "  Verifier time:     " << verifier_time << " s\n\n";
        std::cout << "Verification:\n";
        const bool proof_valid = valid && all_far;
        std::cout << "  Proof valid:       " << (proof_valid ? "true" : "false") << "\n";
        std::cout << "  Claimed result:    " << (proof_valid ? "PROJECTED FAR" : "NOT PROVEN FAR") << "\n";
        write_json(opts, proof_valid, all_far, nearest_index, nearest_distance, prover_time, sumcheck_prover_time,
                   kzh_opening_prover_time, verifier_time, proof_kb, ram_gib,
                   database_clipped, query_clipped,
                   database_min, database_max, query_min, query_max);
        return proof_valid ? 0 : 1;
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 2;
    }
}
