#include "lsh_farness.hpp"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

namespace {

using i128 = __int128_t;
using u128 = __uint128_t;

struct WallTimer {
    std::chrono::high_resolution_clock::time_point t0;
    void start() { t0 = std::chrono::high_resolution_clock::now(); }
    double seconds() const {
        auto t1 = std::chrono::high_resolution_clock::now();
        return std::chrono::duration<double>(t1 - t0).count();
    }
};

struct KzhMetricsLocal {
    double prove_time_sec = 0.0;
    double verify_time_sec = 0.0;
    double srs_load_time_sec = 0.0;
    double input_load_time_sec = 0.0;
    u64 proof_size_bytes = 0;
    u64 commitment_size_bytes = 0;
    u64 opening_size_bytes = 0;
};

std::atomic<unsigned long long> kzh_tmp_counter{0};
std::mutex kzh_srs_mutex;

struct Projection {
    std::vector<i64> r;
    i64 b = 0;
};

struct LshData {
    std::vector<std::vector<i64>> vectors;
    std::vector<std::vector<Projection>> projections;
    std::vector<std::vector<F>> labels;
    std::vector<std::vector<F>> polynomials;
    LshEncodingBounds bounds;
};

struct QueryProofData {
    std::vector<F> query_labels;
    std::vector<F> eval_values;
    std::vector<F> opening_values;
    std::vector<std::string> artifact_paths;
    bool all_nonzero = false;
};

static std::string path_join(const std::string &a, const std::string &b) {
    if (a.empty() || a == ".") return b;
    if (a.back() == '/') return a + b;
    return a + "/" + b;
}

static bool path_exists(const std::string &path) {
    struct stat st {};
    return ::stat(path.c_str(), &st) == 0;
}

static bool is_dir(const std::string &path) {
    struct stat st {};
    return ::stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

static bool ensure_dir(const std::string &path) {
    if (path.empty()) return false;
    if (is_dir(path)) return true;
    std::string cur;
    for (size_t i = 0; i < path.size(); ++i) {
        char ch = path[i];
        cur.push_back(ch);
        if (ch != '/' && i + 1 != path.size()) continue;
        if (cur.empty() || cur == "/") continue;
        if (!is_dir(cur) && ::mkdir(cur.c_str(), 0755) != 0 && errno != EEXIST) return false;
    }
    return is_dir(path) || ::mkdir(path.c_str(), 0755) == 0 || errno == EEXIST;
}

static std::string parent_dir(const std::string &path) {
    size_t pos = path.find_last_of('/');
    if (pos == std::string::npos) return ".";
    if (pos == 0) return "/";
    return path.substr(0, pos);
}

static u64 file_size(const std::string &path) {
    struct stat st {};
    if (::stat(path.c_str(), &st) != 0) return 0;
    return static_cast<u64>(st.st_size);
}

static std::string read_file(const std::string &path) {
    std::ifstream in(path, std::ios::binary);
    if (!in.is_open()) throw std::runtime_error("failed to open " + path);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

static void write_text(const std::string &path, const std::string &content) {
    if (!ensure_dir(parent_dir(path))) throw std::runtime_error("failed to create " + parent_dir(path));
    std::ofstream out(path, std::ios::binary);
    if (!out.is_open()) throw std::runtime_error("failed to write " + path);
    out << content;
}

static std::string shell_quote(const std::string &input) {
    std::string out = "'";
    for (char ch : input) {
        if (ch == '\'') out += "'\\''";
        else out += ch;
    }
    out += "'";
    return out;
}

static bool run_command(const std::string &cmd) {
    int rc = std::system(cmd.c_str());
    if (rc == -1) return false;
    if (WIFEXITED(rc)) return WEXITSTATUS(rc) == 0;
    return false;
}

static std::string env_or(const char *name, const std::string &fallback) {
    const char *v = std::getenv(name);
    return (v && *v) ? std::string(v) : fallback;
}

static std::string kzh_bin() {
    const char *env = std::getenv("ZKCNN_KZH_BIN");
    if (env && *env) return std::string(env);
    if (path_exists("kzh_gnark/zkcnn_kzh_cli")) return "kzh_gnark/zkcnn_kzh_cli";
    if (path_exists("SNARKPEG_Commit/kzh_gnark/zkcnn_kzh_cli")) return "SNARKPEG_Commit/kzh_gnark/zkcnn_kzh_cli";
    return "kzh_gnark/zkcnn_kzh_cli";
}

static std::string kzh_srs_dir() {
    const char *env = std::getenv("ZKCNN_KZH_SRS_DIR");
    if (env && *env) return std::string(env);
    if (path_exists("SNARKPEG_Commit")) return "SNARKPEG_Commit/output/kzh_srs";
    return "output/kzh_srs";
}

static std::string int128_to_string(i128 v) {
    if (v == 0) return "0";
    bool neg = v < 0;
    u128 x = neg ? static_cast<u128>(-v) : static_cast<u128>(v);
    std::string s;
    while (x) { s.push_back(char('0' + x % 10)); x /= 10; }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

static std::string uint128_to_string(u128 x) {
    if (x == 0) return "0";
    std::string s;
    while (x) { s.push_back(char('0' + x % 10)); x /= 10; }
    std::reverse(s.begin(), s.end());
    return s;
}

static i128 parse_i128_decimal(const std::string &s) {
    if (s.empty()) throw std::runtime_error("empty signed integer");
    bool neg = s[0] == '-';
    size_t pos = neg ? 1 : 0;
    if (pos == s.size()) throw std::runtime_error("invalid signed integer: " + s);
    i128 value = 0;
    for (; pos < s.size(); ++pos) {
        if (s[pos] < '0' || s[pos] > '9') throw std::runtime_error("invalid signed integer: " + s);
        value = value * 10 + static_cast<int>(s[pos] - '0');
    }
    return neg ? -value : value;
}

static u128 parse_u128_decimal(const std::string &s) {
    if (s.empty()) throw std::runtime_error("empty unsigned integer");
    u128 value = 0;
    for (char ch : s) {
        if (ch < '0' || ch > '9') throw std::runtime_error("invalid unsigned integer: " + s);
        value = value * 10 + static_cast<unsigned>(ch - '0');
    }
    return value;
}

static F field_from_i128(i128 v) {
    F out;
    out.setStr(int128_to_string(v), 10);
    return out;
}

static F field_from_u128(u128 v) {
    F out;
    out.setStr(uint128_to_string(v), 10);
    return out;
}

static std::string field_to_string(const F &x) {
    std::ostringstream ss;
    ss << x;
    return ss.str();
}

static F field_from_string(const std::string &s) {
    F x;
    x.setStr(s, 10);
    return x;
}

static bool write_u64(std::ofstream &out, u64 value) {
    unsigned char buf[8];
    for (int i = 0; i < 8; ++i) buf[i] = static_cast<unsigned char>((value >> (8 * i)) & 0xFF);
    out.write(reinterpret_cast<const char *>(buf), 8);
    return static_cast<bool>(out);
}

static bool write_field_scalar(std::ofstream &out, const F &value) {
    unsigned char buf[32];
    std::memset(buf, 0, sizeof(buf));
    value.getLittleEndian(buf, sizeof(buf));
    out.write(reinterpret_cast<const char *>(buf), sizeof(buf));
    return static_cast<bool>(out);
}

static bool write_field_vector_file(const std::string &path, const std::vector<F> &values) {
    if (!ensure_dir(parent_dir(path))) return false;
    std::ofstream out(path, std::ios::binary);
    if (!out.is_open()) return false;
    if (!write_u64(out, values.size())) return false;
    for (const auto &value : values) if (!write_field_scalar(out, value)) return false;
    return true;
}

static bool write_field_value_file(const std::string &path, const F &value) {
    if (!ensure_dir(parent_dir(path))) return false;
    std::ofstream out(path, std::ios::binary);
    if (!out.is_open()) return false;
    return write_field_scalar(out, value);
}

static bool read_field_vector_file(const std::string &path, std::vector<F> &values) {
    std::ifstream in(path, std::ios::binary);
    if (!in.is_open()) return false;
    unsigned char len_buf[8];
    in.read(reinterpret_cast<char *>(len_buf), 8);
    if (!in) return false;
    u64 len = 0;
    for (int i = 0; i < 8; ++i) len |= (u64(len_buf[i]) << (8 * i));
    values.resize(len);
    for (u64 i = 0; i < len; ++i) {
        unsigned char buf[32];
        in.read(reinterpret_cast<char *>(buf), 32);
        if (!in) return false;
        values[i].setLittleEndianMod(buf, 32);
    }
    return true;
}

static bool parse_metrics_file(const std::string &path, KzhMetricsLocal &m) {
    std::ifstream in(path);
    if (!in.is_open()) return false;
    std::string key, value;
    while (in >> key >> value) {
        double d = std::atof(value.c_str());
        if (key == "prove_time_sec") m.prove_time_sec = d;
        else if (key == "verify_time_sec") m.verify_time_sec = d;
        else if (key == "srs_load_time_sec") m.srs_load_time_sec = d;
        else if (key == "input_load_time_sec") m.input_load_time_sec = d;
        else if (key == "proof_size_bytes") m.proof_size_bytes = static_cast<u64>(std::strtoull(value.c_str(), nullptr, 10));
        else if (key == "commitment_size_bytes") m.commitment_size_bytes = static_cast<u64>(std::strtoull(value.c_str(), nullptr, 10));
        else if (key == "opening_size_bytes") m.opening_size_bytes = static_cast<u64>(std::strtoull(value.c_str(), nullptr, 10));
    }
    return true;
}

static u32 ceil_log2_u64(u64 n) {
    if (n <= 1) return 0;
    --n;
    u32 r = 0;
    while (n) { ++r; n >>= 1; }
    return r;
}

static u64 next_pow2_u64(u64 n) {
    if (n <= 1) return 1;
    return 1ULL << ceil_log2_u64(n);
}

static std::vector<F> pad_pow2(std::vector<F> v) {
    v.resize(next_pow2_u64(v.size()), F_ZERO);
    return v;
}

static std::vector<F> reverse_vec(std::vector<F> v) {
    std::reverse(v.begin(), v.end());
    return v;
}

static F mle_eval_with_go_semantics(const std::vector<F> &poly, const std::vector<F> &point_written) {
    std::vector<F> r = reverse_vec(point_written);
    std::vector<F> cur = poly;
    u64 n = cur.size();
    for (size_t j = 0; j < r.size(); ++j) {
        u64 half = n >> 1;
        for (u64 i = 0; i < half; ++i) cur[i] = cur[i] * (F_ONE - r[j]) + cur[i + half] * r[j];
        n = half;
    }
    return cur.empty() ? F_ZERO : cur[0];
}

static bool ensure_kzh_srs(u8 num_vars) {
    std::lock_guard<std::mutex> lock(kzh_srs_mutex);
    std::string bin = kzh_bin();
    if (!path_exists(bin)) {
        std::cerr << "Missing KZH sidecar binary: " << bin << "\n";
        return false;
    }
    std::string srs_dir = kzh_srs_dir();
    if (!ensure_dir(srs_dir)) return false;
    std::string srs = path_join(srs_dir, "bls12_381_KZH4_gnark_n" + std::to_string((int)num_vars) + ".srs");
    if (path_exists(srs)) return true;
    std::ostringstream cmd;
    cmd << shell_quote(bin) << " setup --num-vars " << (int)num_vars << " --srs " << shell_quote(srs);
    return run_command(cmd.str());
}

static bool kzh_prove_artifact(const std::vector<F> &poly,
                               const std::vector<F> &point_written,
                               const F &value,
                               const std::string &artifact,
                               KzhMetricsLocal &metrics) {
    if (poly.empty() || (poly.size() & (poly.size() - 1))) return false;
    u8 num_vars = static_cast<u8>(ceil_log2_u64(poly.size()));
    if (!ensure_kzh_srs(num_vars)) return false;
    std::string tmp = "/tmp/far-kzh-" + std::to_string((long long)::getpid()) + "-" + std::to_string(kzh_tmp_counter.fetch_add(1));
    if (!ensure_dir(tmp)) return false;
    std::string poly_path = path_join(tmp, "poly.bin");
    std::string point_path = path_join(tmp, "point.bin");
    std::string value_path = path_join(tmp, "value.bin");
    std::string metrics_path = path_join(tmp, "metrics.txt");
    if (!write_field_vector_file(poly_path, poly) || !write_field_vector_file(point_path, point_written) || !write_field_value_file(value_path, value)) return false;
    if (!ensure_dir(parent_dir(artifact))) return false;
    std::string srs = path_join(kzh_srs_dir(), "bls12_381_KZH4_gnark_n" + std::to_string((int)num_vars) + ".srs");
    std::ostringstream cmd;
    cmd << shell_quote(kzh_bin()) << " prove --srs " << shell_quote(srs)
        << " --poly " << shell_quote(poly_path)
        << " --point " << shell_quote(point_path)
        << " --artifact " << shell_quote(artifact)
        << " --metrics " << shell_quote(metrics_path);
    bool ok = run_command(cmd.str());
    if (ok) parse_metrics_file(metrics_path, metrics);
    ::unlink(poly_path.c_str()); ::unlink(point_path.c_str()); ::unlink(value_path.c_str()); ::unlink(metrics_path.c_str()); ::rmdir(tmp.c_str());
    return ok;
}

static bool kzh_verify_artifact(const std::vector<F> &point_written,
                                const F &value,
                                u8 num_vars,
                                const std::string &artifact,
                                KzhMetricsLocal &metrics) {
    if (!ensure_kzh_srs(num_vars)) return false;
    std::string tmp = "/tmp/far-kzhv-" + std::to_string((long long)::getpid()) + "-" + std::to_string(kzh_tmp_counter.fetch_add(1));
    if (!ensure_dir(tmp)) return false;
    std::string point_path = path_join(tmp, "point.bin");
    std::string value_path = path_join(tmp, "value.bin");
    std::string metrics_path = path_join(tmp, "metrics.txt");
    if (!write_field_vector_file(point_path, point_written) || !write_field_value_file(value_path, value)) return false;
    std::string srs = path_join(kzh_srs_dir(), "bls12_381_KZH4_gnark_n" + std::to_string((int)num_vars) + ".srs");
    std::ostringstream cmd;
    cmd << shell_quote(kzh_bin()) << " verify --srs " << shell_quote(srs)
        << " --point " << shell_quote(point_path)
        << " --value " << shell_quote(value_path)
        << " --artifact " << shell_quote(artifact)
        << " --metrics " << shell_quote(metrics_path);
    bool ok = run_command(cmd.str());
    if (ok) parse_metrics_file(metrics_path, metrics);
    ::unlink(point_path.c_str()); ::unlink(value_path.c_str()); ::unlink(metrics_path.c_str()); ::rmdir(tmp.c_str());
    return ok;
}

static bool kzh_same_commitment(const std::string &left, const std::string &right) {
    std::ostringstream cmd;
    cmd << shell_quote(kzh_bin()) << " same-commitment --left " << shell_quote(left) << " --right " << shell_quote(right);
    return run_command(cmd.str());
}

static u64 splitmix64(u64 &x) {
    u64 z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static i64 sample_signed(u64 &state, u32 bits) {
    if (bits == 0) return 0;
    if (bits >= 62) bits = 62;
    u64 span = 1ULL << bits;
    i64 minv = -(i64(1) << (bits - 1));
    return minv + static_cast<i64>(splitmix64(state) % span);
}

static void init_param_bounds(LshParams &p) {
    p.coord_min = -(i64(1) << (p.coord_bits - 1));
    p.coord_max = (i64(1) << (p.coord_bits - 1)) - 1;
    p.projection_min = -(i64(1) << (p.projection_bits - 1));
    p.projection_max = (i64(1) << (p.projection_bits - 1)) - 1;
    p.shift_bits = ceil_log2_u64((u64)std::max<i64>(1, p.bucket_width));
}

static std::pair<i128,i128> mul_bounds(i128 a0, i128 a1, i128 b0, i128 b1) {
    i128 v[4] = {a0*b0, a0*b1, a1*b0, a1*b1};
    return {std::min(std::min(v[0], v[1]), std::min(v[2], v[3])), std::max(std::max(v[0], v[1]), std::max(v[2], v[3]))};
}

static i128 floor_div_q(i128 numerator, i128 denominator) {
    if (denominator <= 0) throw std::runtime_error("bucket width must be positive");
    i128 q = numerator / denominator;
    i128 r = numerator % denominator;
    if (r != 0 && numerator < 0) --q;
    return q;
}

static i128 floor_div_s(i128 numerator, i128 denominator) {
    i128 q = floor_div_q(numerator, denominator);
    return numerator - q * denominator;
}

static LshEncodingBounds compute_bounds(const LshParams &p) {
    LshEncodingBounds b;
    auto mb = mul_bounds(p.coord_min, p.coord_max, p.projection_min, p.projection_max);
    i128 inner_min = mb.first * static_cast<i128>(p.dimension);
    i128 inner_max = mb.second * static_cast<i128>(p.dimension);
    i128 numerator_min = inner_min;
    i128 numerator_max = inner_max + (p.bucket_width - 1);
    i128 bucket_min = floor_div_q(numerator_min, p.bucket_width);
    i128 bucket_max = floor_div_q(numerator_max, p.bucket_width);
    i128 offset = -bucket_min;
    u128 range = static_cast<u128>(bucket_max - bucket_min + 1);
    u128 base = 1;
    u32 bits = 0;
    while (base < range) { base <<= 1; ++bits; }
    u128 max_label = 0;
    u128 pow = 1;
    for (u64 j = 0; j < p.hashes_per_table; ++j) {
        max_label += (range - 1) * pow;
        pow *= base;
    }
    b.inner_product_min = int128_to_string(inner_min);
    b.inner_product_max = int128_to_string(inner_max);
    b.bucket_min = int128_to_string(bucket_min);
    b.bucket_max = int128_to_string(bucket_max);
    b.bucket_offset = int128_to_string(offset);
    b.packing_base = uint128_to_string(base);
    b.max_encoded_label = uint128_to_string(max_label);
    b.bucket_bits = bits;
    b.valid = (bits * p.hashes_per_table) < 240;
    return b;
}

static std::vector<std::vector<Projection>> make_projections(const LshParams &params) {
    std::vector<std::vector<Projection>> out(params.tables, std::vector<Projection>(params.hashes_per_table));
    u64 s = params.seed ^ 0x4c53484641524e45ULL;
    for (u64 t = 0; t < params.tables; ++t) {
        for (u64 j = 0; j < params.hashes_per_table; ++j) {
            out[t][j].r.resize(params.dimension);
            for (u64 dim = 0; dim < params.dimension; ++dim) out[t][j].r[dim] = sample_signed(s, params.projection_bits);
            out[t][j].b = static_cast<i64>(splitmix64(s) % static_cast<u64>(params.bucket_width));
        }
    }
    return out;
}

static std::vector<std::vector<i64>> generate_vectors(const LshParams &params, const std::string &distribution) {
    std::vector<std::vector<i64>> v(params.n, std::vector<i64>(params.dimension));
    u64 s = params.seed ^ 0x44425441424c4555ULL;
    for (u64 i = 0; i < params.n; ++i) {
        for (u64 d = 0; d < params.dimension; ++d) {
            if (distribution == "zeros") v[i][d] = 0;
            else v[i][d] = sample_signed(s, params.coord_bits);
        }
    }
    return v;
}

static std::vector<std::vector<i64>> load_vectors_text(const std::string &path, u64 n, u64 d) {
    std::ifstream in(path);
    if (!in.is_open()) throw std::runtime_error("failed to open vector input " + path);
    std::vector<std::vector<i64>> out;
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    for (char &ch : content) if (ch == ',') ch = ' ';
    std::stringstream ss(content);
    for (u64 i = 0; i < n; ++i) {
        std::vector<i64> row(d);
        for (u64 j = 0; j < d; ++j) {
            if (!(ss >> row[j])) throw std::runtime_error("not enough entries in vector input");
        }
        out.push_back(row);
    }
    return out;
}

static std::vector<std::vector<i64>> load_or_generate_database(const SetupOptions &opts) {
    if (opts.database_path.empty() || opts.database_path == "synthetic" || opts.database_path == "synthetic:uniform" || !path_exists(opts.database_path)) {
        return generate_vectors(opts.params, opts.distribution);
    }
    return load_vectors_text(opts.database_path, opts.params.n, opts.params.dimension);
}

static i128 inner_product_projection(const std::vector<i64> &v, const std::vector<i64> &r) {
    if (v.size() != r.size()) throw std::runtime_error("projection dimension mismatch");
    i128 acc = 0;
    for (size_t i = 0; i < v.size(); ++i) acc += static_cast<i128>(v[i]) * static_cast<i128>(r[i]);
    return acc;
}

static F encode_label_for_vector(const std::vector<i64> &v,
                                 const std::vector<Projection> &table,
                                 const LshParams &params,
                                 const LshEncodingBounds &bounds) {
    i128 offset = parse_i128_decimal(bounds.bucket_offset);
    u128 base = parse_u128_decimal(bounds.packing_base);
    u128 packed = 0;
    u128 pow = 1;
    for (u64 j = 0; j < params.hashes_per_table; ++j) {
        i128 num = inner_product_projection(v, table[j].r) + table[j].b;
        i128 q = floor_div_q(num, params.bucket_width);
        i128 enc = q + offset;
        if (enc < 0) throw std::runtime_error("negative encoded bucket");
        packed += static_cast<u128>(enc) * pow;
        pow *= base;
    }
    return field_from_u128(packed);
}

static std::vector<std::vector<F>> compute_labels(const std::vector<std::vector<i64>> &db,
                                                   const std::vector<std::vector<Projection>> &proj,
                                                   const LshParams &params,
                                                   const LshEncodingBounds &bounds) {
    std::vector<std::vector<F>> labels(params.tables, std::vector<F>(params.n));
    for (u64 t = 0; t < params.tables; ++t)
        for (u64 i = 0; i < params.n; ++i)
            labels[t][i] = encode_label_for_vector(db[i], proj[t], params, bounds);
    return labels;
}

static std::vector<F> characteristic_poly(const std::vector<F> &labels) {
    std::vector<F> coeff(1, F_ONE);
    for (const F &y : labels) {
        std::vector<F> next(coeff.size() + 1, F_ZERO);
        for (size_t i = 0; i < coeff.size(); ++i) {
            next[i] = next[i] - coeff[i] * y;
            next[i + 1] = next[i + 1] + coeff[i];
        }
        coeff.swap(next);
    }
    return coeff;
}

static F eval_poly(const std::vector<F> &coeff, const F &x) {
    F acc = F_ZERO;
    for (size_t i = coeff.size(); i > 0; --i) acc = acc * x + coeff[i - 1];
    return acc;
}

static std::vector<F> flatten_database_field(const std::vector<std::vector<i64>> &db) {
    std::vector<F> out;
    for (const auto &row : db) for (i64 x : row) out.push_back(field_from_i128(x));
    return pad_pow2(out);
}

static void write_database_private(const std::string &path, const std::vector<std::vector<i64>> &db) {
    std::ostringstream ss;
    for (const auto &row : db) {
        for (size_t j = 0; j < row.size(); ++j) { if (j) ss << ' '; ss << row[j]; }
        ss << '\n';
    }
    write_text(path, ss.str());
}

static std::vector<i64> load_query_text(const std::string &path, u64 d) {
    std::ifstream in(path);
    if (!in.is_open()) throw std::runtime_error("failed to open query " + path);
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    for (char &ch : content) if (ch == ',') ch = ' ';
    std::stringstream ss(content);
    std::vector<i64> q(d);
    for (u64 i = 0; i < d; ++i) if (!(ss >> q[i])) throw std::runtime_error("query has too few entries");
    return q;
}

static void write_query_text(const std::string &path, const std::vector<i64> &q) {
    std::ostringstream ss;
    for (size_t i = 0; i < q.size(); ++i) { if (i) ss << ' '; ss << q[i]; }
    ss << '\n';
    write_text(path, ss.str());
}

static std::vector<i64> generate_far_query(const LshParams &params) {
    std::vector<i64> q(params.dimension);
    i64 high = params.coord_max;
    for (u64 i = 0; i < params.dimension; ++i) q[i] = (i % 2) ? -high : high;
    return q;
}

static std::vector<i64> generate_random_query(const LshParams &params, u64 salt) {
    std::vector<i64> q(params.dimension);
    u64 s = params.seed ^ 0x51554552594d4f44ULL ^ (salt * 0x9e3779b97f4a7c15ULL);
    for (u64 i = 0; i < params.dimension; ++i) q[i] = sample_signed(s, params.coord_bits);
    return q;
}

static std::vector<i64> generate_query_for_mode(const LshParams &params,
                                                const std::vector<std::vector<i64>> &db,
                                                const std::string &mode,
                                                u64 salt) {
    if ((mode == "identical" || mode == "collision") && !db.empty()) return db[0];
    if (mode == "random") return generate_random_query(params, salt);
    return generate_far_query(params);
}

struct ExactDistanceInfo {
    bool available = false;
    u64 nearest_index = 0;
    double min_distance = 0.0;
    bool ball_empty = true;
};

static ExactDistanceInfo exact_distance_scan(const std::vector<std::vector<i64>> &db,
                                             const std::vector<i64> &query,
                                             double tau) {
    ExactDistanceInfo info;
    if (db.empty()) return info;
    long double best = std::numeric_limits<long double>::infinity();
    u64 best_i = 0;
    for (u64 i = 0; i < db.size(); ++i) {
        long double sq = 0;
        for (u64 j = 0; j < query.size(); ++j) {
            long double diff = static_cast<long double>(query[j]) - static_cast<long double>(db[i][j]);
            sq += diff * diff;
        }
        if (sq < best) { best = sq; best_i = i; }
    }
    info.available = true;
    info.nearest_index = best_i;
    info.min_distance = std::sqrt(static_cast<double>(best));
    info.ball_empty = tau <= 0.0 || info.min_distance > tau;
    return info;
}

static u64 direct_lsh_collision_tables(const std::vector<std::vector<i64>> &db,
                                       const std::vector<i64> &query,
                                       const LshParams &params,
                                       const LshEncodingBounds &bounds) {
    auto projections = make_projections(params);
    auto labels = compute_labels(db, projections, params, bounds);
    std::vector<F> qlabels(params.tables);
    for (u64 t = 0; t < params.tables; ++t) qlabels[t] = encode_label_for_vector(query, projections[t], params, bounds);
    u64 collisions = 0;
    for (u64 t = 0; t < params.tables; ++t) {
        bool found = false;
        for (u64 i = 0; i < params.n; ++i) {
            if (labels[t][i] == qlabels[t]) { found = true; break; }
        }
        if (found) ++collisions;
    }
    return collisions;
}

static std::vector<F> deterministic_point(u32 num_vars, const std::string &tag, u64 seed) {
    std::vector<F> p(num_vars);
    u64 s = seed ^ 0xa5a5f00d12345678ULL;
    for (char ch : tag) s += static_cast<unsigned char>(ch) + 0x9e3779b97f4a7c15ULL;
    for (u32 i = 0; i < num_vars; ++i) {
        u64 raw = splitmix64(s);
        p[i] = F(raw);
    }
    return p;
}

static std::vector<F> univariate_mle_point_written(const F &q, u32 num_vars, F &denom) {
    std::vector<F> low_to_high(num_vars);
    denom = F_ONE;
    F pow = q;
    for (u32 j = 0; j < num_vars; ++j) {
        F one_plus = F_ONE + pow;
        if (one_plus.isZero()) throw std::runtime_error("unsupported evaluation point: denominator is zero in univariate-to-MLE transform");
        F inv;
        F::inv(inv, one_plus);
        low_to_high[j] = pow * inv;
        denom = denom * one_plus;
        pow = pow * pow;
    }
    return low_to_high;
}

static F univariate_opening_value(const F &z, const F &denom) {
    F inv;
    F::inv(inv, denom);
    return z * inv;
}

static std::string json_escape(const std::string &s) {
    std::ostringstream out;
    for (char ch : s) {
        if (ch == '\\' || ch == '"') out << '\\' << ch;
        else if (ch == '\n') out << "\\n";
        else out << ch;
    }
    return out.str();
}

static std::string json_field_array(const std::vector<F> &xs) {
    std::ostringstream ss;
    ss << '[';
    for (size_t i = 0; i < xs.size(); ++i) { if (i) ss << ','; ss << '"' << field_to_string(xs[i]) << '"'; }
    ss << ']';
    return ss.str();
}

static bool json_find_number(const std::string &j, const std::string &key, long long &out) {
    std::string pat = "\"" + key + "\"";
    size_t p = j.find(pat);
    if (p == std::string::npos) return false;
    p = j.find(':', p);
    if (p == std::string::npos) return false;
    ++p;
    while (p < j.size() && (j[p] == ' ' || j[p] == '\n' || j[p] == '\t')) ++p;
    char *end = nullptr;
    out = std::strtoll(j.c_str() + p, &end, 10);
    return end != j.c_str() + p;
}

static bool json_find_double(const std::string &j, const std::string &key, double &out) {
    std::string pat = "\"" + key + "\"";
    size_t p = j.find(pat);
    if (p == std::string::npos) return false;
    p = j.find(':', p);
    if (p == std::string::npos) return false;
    ++p;
    while (p < j.size() && (j[p] == ' ' || j[p] == '\n' || j[p] == '\t')) ++p;
    char *end = nullptr;
    out = std::strtod(j.c_str() + p, &end);
    return end != j.c_str() + p;
}

static std::string json_find_string(const std::string &j, const std::string &key) {
    std::string pat = "\"" + key + "\"";
    size_t p = j.find(pat);
    if (p == std::string::npos) return "";
    p = j.find(':', p);
    if (p == std::string::npos) return "";
    p = j.find('"', p + 1);
    if (p == std::string::npos) return "";
    size_t e = j.find('"', p + 1);
    if (e == std::string::npos) return "";
    return j.substr(p + 1, e - p - 1);
}

static std::vector<F> json_find_field_array(const std::string &j, const std::string &key) {
    std::vector<F> out;
    std::string pat = "\"" + key + "\"";
    size_t p = j.find(pat);
    if (p == std::string::npos) return out;
    p = j.find('[', p);
    size_t e = j.find(']', p);
    if (p == std::string::npos || e == std::string::npos) return out;
    size_t cur = p;
    while (true) {
        size_t q0 = j.find('"', cur);
        if (q0 == std::string::npos || q0 > e) break;
        size_t q1 = j.find('"', q0 + 1);
        if (q1 == std::string::npos || q1 > e) break;
        out.push_back(field_from_string(j.substr(q0 + 1, q1 - q0 - 1)));
        cur = q1 + 1;
    }
    return out;
}

static std::vector<std::string> json_extract_case_objects(const std::string &j) {
    std::vector<std::string> cases;
    std::string pat = "\"cases\"";
    size_t p = j.find(pat);
    if (p == std::string::npos) return cases;
    p = j.find('[', p);
    if (p == std::string::npos) return cases;
    size_t i = p + 1;
    while (i < j.size()) {
        while (i < j.size() && j[i] != '{' && j[i] != ']') ++i;
        if (i >= j.size() || j[i] == ']') break;
        size_t start = i;
        int depth = 0;
        bool in_string = false;
        bool escape = false;
        for (; i < j.size(); ++i) {
            char ch = j[i];
            if (escape) { escape = false; continue; }
            if (ch == '\\') { escape = in_string; continue; }
            if (ch == '"') { in_string = !in_string; continue; }
            if (in_string) continue;
            if (ch == '{') ++depth;
            else if (ch == '}') {
                --depth;
                if (depth == 0) {
                    cases.push_back(j.substr(start, i - start + 1));
                    ++i;
                    break;
                }
            }
        }
    }
    return cases;
}

static double mean_value(const std::vector<double> &values) {
    if (values.empty()) return 0.0;
    double sum = 0.0;
    for (double v : values) sum += v;
    return sum / static_cast<double>(values.size());
}

static double median_value(std::vector<double> values) {
    if (values.empty()) return 0.0;
    std::sort(values.begin(), values.end());
    size_t mid = values.size() / 2;
    if (values.size() % 2) return values[mid];
    return (values[mid - 1] + values[mid]) / 2.0;
}

static double stddev_value(const std::vector<double> &values) {
    if (values.size() < 2) return 0.0;
    double mean = mean_value(values);
    double acc = 0.0;
    for (double v : values) {
        double diff = v - mean;
        acc += diff * diff;
    }
    return std::sqrt(acc / static_cast<double>(values.size() - 1));
}

static LshParams read_params(const std::string &snapshot_dir) {
    std::string j = read_file(path_join(snapshot_dir, "metadata.json"));
    LshParams p;
    long long v = 0;
    if (json_find_number(j, "N", v)) p.n = (u64)v;
    if (json_find_number(j, "dimension", v)) p.dimension = (u64)v;
    if (json_find_number(j, "tables", v)) p.tables = (u64)v;
    if (json_find_number(j, "hashes_per_table", v)) p.hashes_per_table = (u64)v;
    if (json_find_number(j, "bucket_width", v)) p.bucket_width = v;
    if (json_find_number(j, "seed", v)) p.seed = (u64)v;
    if (json_find_number(j, "coordinate_bit_width", v)) p.coord_bits = (u32)v;
    if (json_find_number(j, "projection_coefficient_bit_width", v)) p.projection_bits = (u32)v;
    init_param_bounds(p);
    return p;
}

static std::string metadata_json(const LshParams &p, const LshEncodingBounds &b, u64 padded_db, u64 padded_poly) {
    std::ostringstream ss;
    ss << "{\n";
    ss << "  \"protocol_version\": \"" << p.protocol_version << "\",\n";
    ss << "  \"field\": \"BLS12-381 scalar field (mcl::bn::Fr)\",\n";
    ss << "  \"commitment_scheme\": \"KZH4 multilinear commitment (gnark-crypto sidecar)\",\n";
    ss << "  \"transcript_hash\": \"SHA-256 for deterministic benchmark challenges; KZH native Fiat-Shamir internally\",\n";
    ss << "  \"N\": " << p.n << ",\n";
    ss << "  \"dimension\": " << p.dimension << ",\n";
    ss << "  \"tables\": " << p.tables << ",\n";
    ss << "  \"hashes_per_table\": " << p.hashes_per_table << ",\n";
    ss << "  \"bucket_width\": " << p.bucket_width << ",\n";
    ss << "  \"seed\": " << p.seed << ",\n";
    ss << "  \"coordinate_bit_width\": " << p.coord_bits << ",\n";
    ss << "  \"projection_coefficient_bit_width\": " << p.projection_bits << ",\n";
    ss << "  \"projection_family\": \"integer_uniform\",\n";
    ss << "  \"shift_bit_width\": " << p.shift_bits << ",\n";
    ss << "  \"coordinate_min\": " << p.coord_min << ",\n";
    ss << "  \"coordinate_max\": " << p.coord_max << ",\n";
    ss << "  \"inner_product_min\": \"" << b.inner_product_min << "\",\n";
    ss << "  \"inner_product_max\": \"" << b.inner_product_max << "\",\n";
    ss << "  \"bucket_min\": \"" << b.bucket_min << "\",\n";
    ss << "  \"bucket_max\": \"" << b.bucket_max << "\",\n";
    ss << "  \"bucket_offset\": \"" << b.bucket_offset << "\",\n";
    ss << "  \"label_packing_base\": \"" << b.packing_base << "\",\n";
    ss << "  \"maximum_encoded_label\": \"" << b.max_encoded_label << "\",\n";
    ss << "  \"bucket_index_bit_width\": " << b.bucket_bits << ",\n";
    ss << "  \"database_commitment_padded_length\": " << padded_db << ",\n";
    ss << "  \"polynomial_commitment_padded_length\": " << padded_poly << ",\n";
    ss << "  \"degree_each_P_t\": " << p.n << ",\n";
    ss << "  \"padding_length_grand_products\": " << next_pow2_u64(p.n) << "\n";
    ss << "}\n";
    return ss.str();
}

static std::string env_json() {
    struct rusage ru {};
    getrusage(RUSAGE_SELF, &ru);
    std::ostringstream ss;
    ss << "\"operating_system\": \"";
#ifdef __APPLE__
    ss << "macOS";
#else
    ss << "Unix";
#endif
    ss << "\", \"logical_core_count\": " << std::max(1u, std::thread::hardware_concurrency())
       << ", \"thread_count\": " << std::max(1u, std::thread::hardware_concurrency());
    return ss.str();
}

static double peak_rss_mib() {
    struct rusage usage {};
    if (getrusage(RUSAGE_SELF, &usage) != 0) return 0.0;
#ifdef __APPLE__
    return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);
#else
    return static_cast<double>(usage.ru_maxrss) / 1024.0;
#endif
}

static double bytes_to_kb(u64 bytes) {
    return static_cast<double>(bytes) / 1024.0;
}

static double peak_rss_gib() {
    return peak_rss_mib() / 1024.0;
}

static void print_setup_summary(const LshParams &p, u64 proof_bytes, double proving_sec, double verifying_sec, bool valid) {
    std::cout << "=== LSH Farness Setup ===\n";
    std::cout << "Parameters:\n";
    std::cout << "  N:                       " << p.n << "\n";
    std::cout << "  Dimension:               " << p.dimension << "\n";
    std::cout << "  Tables:                  " << p.tables << "\n";
    std::cout << "  Hashes per table:        " << p.hashes_per_table << "\n";
    std::cout << "  Bucket width:            " << p.bucket_width << "\n";
    std::cout << "\nSetup phase:\n";
    std::cout << "  Proving time:            " << std::fixed << std::setprecision(6) << proving_sec << " s\n";
    std::cout << "  Verifying time:          " << std::fixed << std::setprecision(6) << verifying_sec << " s\n";
    std::cout << "  Proof size:              " << std::fixed << std::setprecision(3) << bytes_to_kb(proof_bytes) << " KB\n";
    std::cout << "  Peak memory:             " << std::fixed << std::setprecision(6) << peak_rss_gib() << " GiB\n";
    std::cout << "  Setup proof valid:       " << (valid ? "true" : "false") << "\n";
}

static void print_query_summary(const LshParams &p, const QueryProofData &qp, u64 proof_bytes, double proving_sec, double verifying_sec, bool valid) {
    size_t zeros = 0;
    for (const F &z : qp.eval_values) if (z.isZero()) ++zeros;
    std::cout << "=== LSH Farness Query ===\n";
    std::cout << "Parameters:\n";
    std::cout << "  Dimension:               " << p.dimension << "\n";
    std::cout << "  Tables checked:          " << p.tables << "\n";
    std::cout << "  Zero evaluations:        " << zeros << "\n";
    std::cout << "  Result:                  " << (zeros == 0 ? "NO LSH COLLISION" : "LSH COLLISION") << "\n\n";
    std::cout << "Query phase:\n";
    std::cout << "  Proving time:            " << std::fixed << std::setprecision(6) << proving_sec << " s\n";
    std::cout << "  Verifying time:          " << std::fixed << std::setprecision(6) << verifying_sec << " s\n";
    std::cout << "  Proof size:              " << std::fixed << std::setprecision(3) << bytes_to_kb(proof_bytes) << " KB\n";
    std::cout << "  Peak memory:             " << std::fixed << std::setprecision(6) << peak_rss_gib() << " GiB\n";
    std::cout << "  Query proof valid:       " << (valid ? "true" : "false") << "\n";
}

static std::vector<F> labels_for_query(const std::vector<i64> &query, const LshParams &params, const LshEncodingBounds &bounds) {
    auto proj = make_projections(params);
    std::vector<F> out(params.tables);
    for (u64 t = 0; t < params.tables; ++t) out[t] = encode_label_for_vector(query, proj[t], params, bounds);
    return out;
}

static bool params_sane(const LshParams &p, std::string &err) {
    if (p.n == 0 || p.dimension == 0 || p.tables == 0 || p.hashes_per_table == 0) { err = "N, dimension, tables, and hashes-per-table must be positive"; return false; }
    if (p.bucket_width <= 0) { err = "bucket width must be positive"; return false; }
    if ((p.bucket_width & (p.bucket_width - 1)) != 0) { err = "legacy LSH label encoding requires bucket width to be a power of two"; return false; }
    if (p.coord_bits == 0 || p.coord_bits > 30 || p.projection_bits == 0 || p.projection_bits > 30) { err = "coordinate/projection bit widths must be in 1..30"; return false; }
    return true;
}

static std::vector<F> coeffs_for_poly_file(const std::string &path) {
    std::vector<F> v;
    if (!read_field_vector_file(path, v)) throw std::runtime_error("failed to read polynomial coefficients " + path);
    return v;
}

static std::string make_setup_proof_json(const LshParams &p,
                                         const std::vector<F> &db_point,
                                         const F &db_value,
                                         const std::vector<F> &betas,
                                         const std::vector<F> &pbeta,
                                         const std::vector<F> &label_products,
                                         u64 cv_bytes,
                                         u64 cy_bytes,
                                         u64 cl_bytes,
                                         bool relation_ok) {
    std::ostringstream ss;
    ss << "{\n";
    ss << "  \"proof_kind\": \"lsh_setup_transparent_v1\",\n";
    ss << "  \"protocol_version\": \"" << p.protocol_version << "\",\n";
    ss << "  \"setup_relation_checked_with_private_witness\": " << (relation_ok ? "true" : "false") << ",\n";
    ss << "  \"database_opening_point\": " << json_field_array(db_point) << ",\n";
    ss << "  \"database_opening_value\": \"" << field_to_string(db_value) << "\",\n";
    ss << "  \"beta_challenges\": " << json_field_array(betas) << ",\n";
    ss << "  \"polynomial_beta_values\": " << json_field_array(pbeta) << ",\n";
    ss << "  \"label_product_values\": " << json_field_array(label_products) << ",\n";
    ss << "  \"C_V_bytes\": " << cv_bytes << ",\n";
    ss << "  \"total_C_Y_bytes\": " << cy_bytes << ",\n";
    ss << "  \"total_C_L_bytes\": " << cl_bytes << ",\n";
    ss << "  \"logical_polynomial_openings\": " << p.tables << ",\n";
    ss << "  \"physical_polynomial_opening_proofs\": " << p.tables << "\n";
    ss << "}\n";
    return ss.str();
}

static std::string query_proof_json(const QueryProofData &qp) {
    std::ostringstream ss;
    ss << "{\n";
    ss << "  \"proof_kind\": \"lsh_query_public_evaluation_v1\",\n";
    ss << "  \"query_labels\": " << json_field_array(qp.query_labels) << ",\n";
    ss << "  \"evaluation_values\": " << json_field_array(qp.eval_values) << ",\n";
    ss << "  \"opening_values\": " << json_field_array(qp.opening_values) << ",\n";
    ss << "  \"all_polynomial_evaluations_nonzero\": " << (qp.all_nonzero ? "true" : "false") << ",\n";
    ss << "  \"opening_artifacts\": [";
    for (size_t i = 0; i < qp.artifact_paths.size(); ++i) { if (i) ss << ','; ss << '"' << json_escape(qp.artifact_paths[i]) << '"'; }
    ss << "]\n";
    ss << "}\n";
    return ss.str();
}

} // namespace

LshRunResult lsh_setup_run(const SetupOptions &opts_in) {
    LshRunResult rr;
    try {
        SetupOptions opts = opts_in;
        std::string err;
        if (!params_sane(opts.params, err)) throw std::runtime_error(err);
        init_param_bounds(opts.params);
        WallTimer total; total.start();
        if (!ensure_dir(opts.output_dir)) throw std::runtime_error("failed to create output dir");
        ensure_dir(path_join(opts.output_dir, "commitments"));
        ensure_dir(path_join(opts.output_dir, "prover_state"));

        WallTimer t_load; t_load.start();
        auto db = load_or_generate_database(opts);
        double load_sec = t_load.seconds();
        auto bounds = compute_bounds(opts.params);
        if (!bounds.valid) throw std::runtime_error("label packing would exceed supported field representation");
        WallTimer t_lsh; t_lsh.start();
        auto projections = make_projections(opts.params);
        auto labels = compute_labels(db, projections, opts.params, bounds);
        double lsh_sec = t_lsh.seconds();
        WallTimer t_poly; t_poly.start();
        std::vector<std::vector<F>> polys(opts.params.tables);
        for (u64 t = 0; t < opts.params.tables; ++t) polys[t] = characteristic_poly(labels[t]);
        double poly_sec = t_poly.seconds();

        write_database_private(path_join(opts.output_dir, "prover_state/database.txt"), db);
        for (u64 t = 0; t < opts.params.tables; ++t) {
            write_field_vector_file(path_join(opts.output_dir, "prover_state/labels_" + std::to_string(t) + ".bin"), pad_pow2(labels[t]));
            write_field_vector_file(path_join(opts.output_dir, "prover_state/poly_" + std::to_string(t) + ".bin"), pad_pow2(polys[t]));
        }

        auto db_vec = flatten_database_field(db);
        u8 db_vars = static_cast<u8>(ceil_log2_u64(db_vec.size()));
        std::vector<F> db_point = deterministic_point(db_vars, "C_V", opts.params.seed);
        F db_value = mle_eval_with_go_semantics(db_vec, db_point);
        KzhMetricsLocal cvm;
        std::string cv_art = path_join(opts.output_dir, "commitments/C_V.artifact");
        if (!kzh_prove_artifact(db_vec, db_point, db_value, cv_art, cvm)) throw std::runtime_error("KZH C_V commit/open failed");

        u64 cy_bytes = 0, cl_bytes = 0;
        std::vector<F> betas(opts.params.tables), pbeta(opts.params.tables), label_products(opts.params.tables);
        for (u64 t = 0; t < opts.params.tables; ++t) {
            auto label_vec = pad_pow2(labels[t]);
            u8 y_vars = static_cast<u8>(ceil_log2_u64(label_vec.size()));
            std::vector<F> y_point = deterministic_point(y_vars, "C_Y_" + std::to_string(t), opts.params.seed);
            F y_value = mle_eval_with_go_semantics(label_vec, y_point);
            KzhMetricsLocal ym;
            std::string y_art = path_join(opts.output_dir, "commitments/C_Y_" + std::to_string(t) + ".artifact");
            if (!kzh_prove_artifact(label_vec, y_point, y_value, y_art, ym)) throw std::runtime_error("KZH C_Y commit/open failed");
            cy_bytes += ym.commitment_size_bytes;

            betas[t] = deterministic_point(1, "beta_" + std::to_string(t), opts.params.seed)[0];
            pbeta[t] = eval_poly(polys[t], betas[t]);
            F prod = F_ONE;
            for (u64 i = 0; i < opts.params.n; ++i) prod = prod * (betas[t] - labels[t][i]);
            label_products[t] = prod;
            if (prod != pbeta[t]) throw std::runtime_error("internal characteristic polynomial product check failed");

            auto poly_vec = pad_pow2(polys[t]);
            u8 poly_vars = static_cast<u8>(ceil_log2_u64(poly_vec.size()));
            F denom;
            auto point_written = univariate_mle_point_written(betas[t], poly_vars, denom);
            F opening_value = univariate_opening_value(pbeta[t], denom);
            KzhMetricsLocal pm;
            std::string cl_art = path_join(opts.output_dir, "commitments/C_L_" + std::to_string(t) + ".artifact");
            if (!kzh_prove_artifact(poly_vec, point_written, opening_value, cl_art, pm)) throw std::runtime_error("KZH C_L commit/open failed");
            cl_bytes += pm.commitment_size_bytes;
        }

        write_text(path_join(opts.output_dir, "metadata.json"), metadata_json(opts.params, bounds, db_vec.size(), pad_pow2(polys[0]).size()));
        std::string setup_proof = make_setup_proof_json(opts.params, db_point, db_value, betas, pbeta, label_products,
                                                        cvm.commitment_size_bytes, cy_bytes, cl_bytes, true);
        std::string proof_path = path_join(opts.output_dir, "setup_proof.json");
        write_text(proof_path, setup_proof);

        double proving_sec = total.seconds();
        WallTimer t_verify; t_verify.start();
        bool verified = lsh_verify_setup_run({opts.output_dir, proof_path}).ok;
        double verifying_sec = t_verify.seconds();
        double total_sec = total.seconds();
        u64 proof_bytes = file_size(proof_path);
        print_setup_summary(opts.params, proof_bytes, proving_sec, verifying_sec, verified);
        std::ostringstream log;
        log << "{\"phase\":\"setup\",\"valid\":" << (verified ? "true" : "false")
            << ",\"N\":" << opts.params.n << ",\"d\":" << opts.params.dimension
            << ",\"T\":" << opts.params.tables << ",\"k\":" << opts.params.hashes_per_table
            << ",\"w\":" << opts.params.bucket_width
            << ",\"database_loading_sec\":" << load_sec
            << ",\"lsh_projection_computation_sec\":" << lsh_sec
            << ",\"characteristic_polynomial_construction_sec\":" << poly_sec
            << ",\"total_setup_wall_clock_sec\":" << total_sec
            << ",\"setup_proving_time_sec\":" << proving_sec
            << ",\"setup_verifying_time_sec\":" << verifying_sec
            << ",\"C_V_bytes\":" << cvm.commitment_size_bytes
            << ",\"total_C_Y_bytes\":" << cy_bytes
            << ",\"total_C_L_bytes\":" << cl_bytes
            << ",\"setup_proof_bytes\":" << proof_bytes
            << ",\"setup_proof_size_kb\":" << bytes_to_kb(proof_bytes)
            << ",\"peak_setup_rss_mib\":" << peak_rss_mib()
            << ",\"peak_setup_memory_gib\":" << peak_rss_gib()
            << "," << env_json() << "}\n";
        rr.json_log = log.str();
        if (!opts.json_log_path.empty()) write_text(opts.json_log_path, rr.json_log);
        rr.ok = verified;
        rr.message = verified ? "setup complete" : "setup verification failed";
    } catch (const std::exception &e) {
        rr.ok = false; rr.message = e.what();
    }
    return rr;
}

LshRunResult lsh_verify_setup_run(const VerifySetupOptions &opts) {
    LshRunResult rr;
    try {
        auto params = read_params(opts.snapshot_dir);
        auto bounds = compute_bounds(params);
        std::string proof = read_file(opts.proof_path);
        auto db_point = json_find_field_array(proof, "database_opening_point");
        F db_value = field_from_string(json_find_string(proof, "database_opening_value"));
        u8 db_vars = static_cast<u8>(ceil_log2_u64(next_pow2_u64(params.n * params.dimension)));
        KzhMetricsLocal cvm;
        bool ok = kzh_verify_artifact(db_point, db_value, db_vars, path_join(opts.snapshot_dir, "commitments/C_V.artifact"), cvm);
        auto betas = json_find_field_array(proof, "beta_challenges");
        auto pbeta = json_find_field_array(proof, "polynomial_beta_values");
        auto products = json_find_field_array(proof, "label_product_values");
        ok = ok && betas.size() == params.tables && pbeta.size() == params.tables && products.size() == params.tables;
        for (u64 t = 0; ok && t < params.tables; ++t) {
            if (pbeta[t] != products[t]) { ok = false; break; }
            u64 poly_len = next_pow2_u64(params.n + 1);
            u8 vars = static_cast<u8>(ceil_log2_u64(poly_len));
            F denom;
            auto point = univariate_mle_point_written(betas[t], vars, denom);
            F opening_value = univariate_opening_value(pbeta[t], denom);
            KzhMetricsLocal pm;
            ok = ok && kzh_verify_artifact(point, opening_value, vars, path_join(opts.snapshot_dir, "commitments/C_L_" + std::to_string(t) + ".artifact"), pm);
        }
        rr.ok = ok;
        rr.message = ok ? "setup proof valid" : "setup proof invalid";
        rr.json_log = std::string("{\"phase\":\"verify_setup\",\"valid\":") + (ok ? "true" : "false") + "}\n";
        std::cout << "setup proof valid: " << (ok ? "true" : "false") << "\n";
    } catch (const std::exception &e) { rr.ok = false; rr.message = e.what(); }
    return rr;
}

LshRunResult lsh_query_run(const QueryOptions &opts) {
    LshRunResult rr;
    try {
        WallTimer total; total.start();
        auto params = read_params(opts.snapshot_dir);
        auto bounds = compute_bounds(params);
        auto query = load_query_text(opts.query_path, params.dimension);
        auto qlabels = labels_for_query(query, params, bounds);
        QueryProofData qp;
        qp.query_labels = qlabels;
        qp.all_nonzero = true;
        std::string proof_dir = parent_dir(opts.proof_out);
        ensure_dir(proof_dir);
        ensure_dir(path_join(proof_dir, "openings"));
        for (u64 t = 0; t < params.tables; ++t) {
            auto coeff = coeffs_for_poly_file(path_join(opts.snapshot_dir, "prover_state/poly_" + std::to_string(t) + ".bin"));
            F z = eval_poly(coeff, qlabels[t]);
            if (z.isZero()) qp.all_nonzero = false;
            F denom;
            auto point = univariate_mle_point_written(qlabels[t], static_cast<u8>(ceil_log2_u64(coeff.size())), denom);
            F opening_value = univariate_opening_value(z, denom);
            std::string art = path_join(proof_dir, "openings/C_L_" + std::to_string(t) + ".query.artifact");
            KzhMetricsLocal km;
            if (!kzh_prove_artifact(coeff, point, opening_value, art, km)) throw std::runtime_error("query KZH opening failed");
            qp.eval_values.push_back(z);
            qp.opening_values.push_back(opening_value);
            qp.artifact_paths.push_back(path_join("openings", "C_L_" + std::to_string(t) + ".query.artifact"));
        }
        std::string qj = query_proof_json(qp);
        write_text(opts.proof_out, qj);
        u64 proof_json_bytes = file_size(opts.proof_out);
        u64 opening_bytes = 0;
        for (const auto &rel : qp.artifact_paths) opening_bytes += file_size(path_join(proof_dir, rel));
        u64 proof_bytes = proof_json_bytes;
        double proving_sec = total.seconds();
        WallTimer t_verify; t_verify.start();
        bool verified = lsh_verify_query_run({opts.snapshot_dir, opts.query_path, opts.proof_out}).ok;
        double verifying_sec = t_verify.seconds();
        double sec = total.seconds();
        print_query_summary(params, qp, proof_bytes, proving_sec, verifying_sec, verified);
        std::ostringstream log;
        log << "{\"phase\":\"query\",\"valid\":" << (verified ? "true" : "false")
            << ",\"all_polynomial_evaluations_nonzero\":" << (qp.all_nonzero ? "true" : "false")
            << ",\"N\":" << params.n << ",\"d\":" << params.dimension << ",\"T\":" << params.tables << ",\"k\":" << params.hashes_per_table
            << ",\"query_proof_json_bytes\":" << proof_json_bytes
            << ",\"total_opening_proof_bytes\":" << opening_bytes
            << ",\"query_proof_bytes\":" << proof_bytes
            << ",\"query_proof_size_kb\":" << bytes_to_kb(proof_bytes)
            << ",\"logical_polynomial_openings\":" << params.tables
            << ",\"physical_polynomial_opening_proofs\":" << params.tables
            << ",\"query_proving_time_sec\":" << proving_sec
            << ",\"query_verifying_time_sec\":" << verifying_sec
            << ",\"total_query_prover_wall_clock_sec\":" << sec
            << ",\"peak_query_rss_mib\":" << peak_rss_mib()
            << ",\"peak_query_memory_gib\":" << peak_rss_gib() << "}\n";
        rr.json_log = log.str();
        if (!opts.json_log_path.empty()) write_text(opts.json_log_path, rr.json_log);
        rr.ok = verified;
        rr.message = verified ? "query complete" : "query verification failed";
    } catch (const std::exception &e) { rr.ok = false; rr.message = e.what(); }
    return rr;
}

LshRunResult lsh_query_parallel_run(const QueryOptions &opts) {
    LshRunResult rr;
    try {
        WallTimer total; total.start();
        auto params = read_params(opts.snapshot_dir);
        auto bounds = compute_bounds(params);
        auto query = load_query_text(opts.query_path, params.dimension);
        auto qlabels = labels_for_query(query, params, bounds);
        QueryProofData qp;
        qp.query_labels = qlabels;
        qp.eval_values.assign(params.tables, F_ZERO);
        qp.opening_values.assign(params.tables, F_ZERO);
        qp.artifact_paths.assign(params.tables, "");
        qp.all_nonzero = true;

        std::string proof_dir = parent_dir(opts.proof_out);
        ensure_dir(proof_dir);
        ensure_dir(path_join(proof_dir, "openings"));

        struct TableResult {
            bool ok = false;
            bool nonzero = false;
            F eval = F_ZERO;
            F opening = F_ZERO;
            std::string artifact_rel;
            std::string error;
            double coeff_load_sec = 0.0;
            double eval_sec = 0.0;
            double kzh_wall_sec = 0.0;
            double total_sec = 0.0;
            double kzh_reported_prove_sec = 0.0;
            double kzh_srs_load_sec = 0.0;
            double kzh_input_load_sec = 0.0;
        };
        std::vector<TableResult> results(params.tables);
        std::vector<std::thread> workers;
        workers.reserve(params.tables);
        for (u64 t = 0; t < params.tables; ++t) {
            workers.emplace_back([&, t]() {
                try {
                    WallTimer table_timer; table_timer.start();
                    WallTimer coeff_timer; coeff_timer.start();
                    auto coeff = coeffs_for_poly_file(path_join(opts.snapshot_dir, "prover_state/poly_" + std::to_string(t) + ".bin"));
                    results[t].coeff_load_sec = coeff_timer.seconds();
                    WallTimer eval_timer; eval_timer.start();
                    F z = eval_poly(coeff, qlabels[t]);
                    F denom;
                    auto point = univariate_mle_point_written(qlabels[t], static_cast<u8>(ceil_log2_u64(coeff.size())), denom);
                    F opening_value = univariate_opening_value(z, denom);
                    results[t].eval_sec = eval_timer.seconds();
                    std::string rel = path_join("openings", "C_L_" + std::to_string(t) + ".query.artifact");
                    std::string art = path_join(proof_dir, rel);
                    KzhMetricsLocal km;
                    WallTimer kzh_timer; kzh_timer.start();
                    if (!kzh_prove_artifact(coeff, point, opening_value, art, km)) {
                        throw std::runtime_error("query KZH opening failed for table " + std::to_string(t));
                    }
                    results[t].kzh_wall_sec = kzh_timer.seconds();
                    results[t].kzh_reported_prove_sec = km.prove_time_sec;
                    results[t].kzh_srs_load_sec = km.srs_load_time_sec;
                    results[t].kzh_input_load_sec = km.input_load_time_sec;
                    results[t].total_sec = table_timer.seconds();
                    results[t].ok = true;
                    results[t].nonzero = !z.isZero();
                    results[t].eval = z;
                    results[t].opening = opening_value;
                    results[t].artifact_rel = rel;
                } catch (const std::exception &e) {
                    results[t].ok = false;
                    results[t].error = e.what();
                }
            });
        }
        for (auto &worker : workers) worker.join();

        for (u64 t = 0; t < params.tables; ++t) {
            if (!results[t].ok) {
                throw std::runtime_error(results[t].error.empty() ? "parallel query table failed" : results[t].error);
            }
            qp.eval_values[t] = results[t].eval;
            qp.opening_values[t] = results[t].opening;
            qp.artifact_paths[t] = results[t].artifact_rel;
            if (!results[t].nonzero) qp.all_nonzero = false;
        }

        std::string qj = query_proof_json(qp);
        write_text(opts.proof_out, qj);
        u64 proof_json_bytes = file_size(opts.proof_out);
        u64 opening_bytes = 0;
        for (const auto &rel : qp.artifact_paths) opening_bytes += file_size(path_join(proof_dir, rel));
        u64 proof_bytes = proof_json_bytes;
        double proving_sec = total.seconds();
        double table_total_sum_sec = 0.0;
        double table_total_max_sec = 0.0;
        double table_kzh_wall_sum_sec = 0.0;
        double table_kzh_wall_max_sec = 0.0;
        double table_kzh_reported_sum_sec = 0.0;
        double table_kzh_reported_max_sec = 0.0;
        double table_coeff_load_sum_sec = 0.0;
        double table_eval_sum_sec = 0.0;
        double table_srs_load_sum_sec = 0.0;
        double table_input_load_sum_sec = 0.0;
        for (const auto &r : results) {
            table_total_sum_sec += r.total_sec;
            table_total_max_sec = std::max(table_total_max_sec, r.total_sec);
            table_kzh_wall_sum_sec += r.kzh_wall_sec;
            table_kzh_wall_max_sec = std::max(table_kzh_wall_max_sec, r.kzh_wall_sec);
            table_kzh_reported_sum_sec += r.kzh_reported_prove_sec;
            table_kzh_reported_max_sec = std::max(table_kzh_reported_max_sec, r.kzh_reported_prove_sec);
            table_coeff_load_sum_sec += r.coeff_load_sec;
            table_eval_sum_sec += r.eval_sec;
            table_srs_load_sum_sec += r.kzh_srs_load_sec;
            table_input_load_sum_sec += r.kzh_input_load_sec;
        }
        WallTimer t_verify; t_verify.start();
        bool verified = lsh_verify_query_run({opts.snapshot_dir, opts.query_path, opts.proof_out}).ok;
        double verifying_sec = t_verify.seconds();
        double sec = total.seconds();
        print_query_summary(params, qp, proof_bytes, proving_sec, verifying_sec, verified);
        std::ostringstream log;
        log << "{\"phase\":\"query_parallel\",\"valid\":" << (verified ? "true" : "false")
            << ",\"all_polynomial_evaluations_nonzero\":" << (qp.all_nonzero ? "true" : "false")
            << ",\"N\":" << params.n << ",\"d\":" << params.dimension << ",\"T\":" << params.tables << ",\"k\":" << params.hashes_per_table
            << ",\"query_proof_json_bytes\":" << proof_json_bytes
            << ",\"total_opening_proof_bytes\":" << opening_bytes
            << ",\"query_proof_bytes\":" << proof_bytes
            << ",\"query_proof_size_kb\":" << bytes_to_kb(proof_bytes)
            << ",\"logical_polynomial_openings\":" << params.tables
            << ",\"physical_polynomial_opening_proofs\":" << params.tables
            << ",\"query_proving_time_sec\":" << proving_sec
            << ",\"query_verifying_time_sec\":" << verifying_sec
            << ",\"total_query_prover_wall_clock_sec\":" << sec
            << ",\"parallel_tables\":" << params.tables
            << ",\"table_total_sum_sec\":" << table_total_sum_sec
            << ",\"table_total_max_sec\":" << table_total_max_sec
            << ",\"table_kzh_wall_sum_sec\":" << table_kzh_wall_sum_sec
            << ",\"table_kzh_wall_max_sec\":" << table_kzh_wall_max_sec
            << ",\"table_kzh_reported_prove_sum_sec\":" << table_kzh_reported_sum_sec
            << ",\"table_kzh_reported_prove_max_sec\":" << table_kzh_reported_max_sec
            << ",\"table_coeff_load_sum_sec\":" << table_coeff_load_sum_sec
            << ",\"table_eval_sum_sec\":" << table_eval_sum_sec
            << ",\"table_kzh_srs_load_sum_sec\":" << table_srs_load_sum_sec
            << ",\"table_kzh_input_load_sum_sec\":" << table_input_load_sum_sec
            << ",\"peak_query_rss_mib\":" << peak_rss_mib()
            << ",\"peak_query_memory_gib\":" << peak_rss_gib() << "}\n";
        rr.json_log = log.str();
        if (!opts.json_log_path.empty()) write_text(opts.json_log_path, rr.json_log);
        rr.ok = verified;
        rr.message = verified ? "parallel query complete" : "parallel query verification failed";
    } catch (const std::exception &e) { rr.ok = false; rr.message = e.what(); }
    return rr;
}

LshRunResult lsh_verify_query_run(const VerifyQueryOptions &opts) {
    LshRunResult rr;
    try {
        auto params = read_params(opts.snapshot_dir);
        auto bounds = compute_bounds(params);
        auto query = load_query_text(opts.query_path, params.dimension);
        auto expected_labels = labels_for_query(query, params, bounds);
        std::string proof = read_file(opts.proof_path);
        auto labels = json_find_field_array(proof, "query_labels");
        auto evals = json_find_field_array(proof, "evaluation_values");
        auto opening_values = json_find_field_array(proof, "opening_values");
        bool ok = labels.size() == params.tables && evals.size() == params.tables && opening_values.size() == params.tables;
        for (u64 t = 0; ok && t < params.tables; ++t) {
            if (labels[t] != expected_labels[t]) { ok = false; break; }
            if (evals[t].isZero()) { ok = false; break; }
            u64 poly_len = next_pow2_u64(params.n + 1);
            u8 vars = static_cast<u8>(ceil_log2_u64(poly_len));
            F denom;
            auto point = univariate_mle_point_written(labels[t], vars, denom);
            F expected_opening = univariate_opening_value(evals[t], denom);
            if (expected_opening != opening_values[t]) { ok = false; break; }
            std::string query_art = path_join(parent_dir(opts.proof_path), path_join("openings", "C_L_" + std::to_string(t) + ".query.artifact"));
            KzhMetricsLocal km;
            ok = ok && kzh_verify_artifact(point, opening_values[t], vars, query_art, km);
            ok = ok && kzh_same_commitment(path_join(opts.snapshot_dir, "commitments/C_L_" + std::to_string(t) + ".artifact"), query_art);
        }
        rr.ok = ok;
        rr.message = ok ? "query proof valid" : "query proof invalid";
        rr.json_log = std::string("{\"phase\":\"verify_query\",\"valid\":") + (ok ? "true" : "false") + "}\n";
        std::cout << "query proof valid: " << (ok ? "true" : "false") << "\n";
    } catch (const std::exception &e) { rr.ok = false; rr.message = e.what(); }
    return rr;
}

LshRunResult lsh_bench_run(const BenchOptions &opts) {
    LshRunResult rr;
    try {
        std::string out_dir = parent_dir(opts.output_path);
        ensure_dir(out_dir);
        std::ofstream out(opts.output_path, std::ios::app);
        if (!out.is_open()) throw std::runtime_error("failed to open benchmark output");
        std::string config = path_exists(opts.config_path) ? read_file(opts.config_path) : "";
        auto cases = json_extract_case_objects(config);
        if (cases.empty()) cases.push_back(config);
        for (size_t case_idx = 0; case_idx < cases.size(); ++case_idx) {
            const std::string &cj = cases[case_idx];
            long long n=64,d=8,T=2,k=2,w=16,reps=1,seed=7,coord=8,proj=8;
            double tau = 0.0;
            json_find_number(cj, "N", n); json_find_number(cj, "dimension", d); json_find_number(cj, "tables", T);
            json_find_number(cj, "hashes_per_table", k); json_find_number(cj, "bucket_width", w); json_find_number(cj, "repetitions", reps);
            json_find_number(cj, "seed", seed); json_find_number(cj, "coordinate_bit_width", coord); json_find_number(cj, "projection_coefficient_bit_width", proj);
            json_find_double(cj, "tau", tau);
            std::string query_mode = json_find_string(cj, "query_mode");
            if (query_mode.empty()) query_mode = "far";
            std::vector<double> setup_times, query_times;
            for (long long r = 0; r < reps; ++r) {
                std::string snap = path_join("/tmp", "far_lsh_bench_snapshot_" + std::to_string((long long)::getpid()) + "_" + std::to_string(case_idx) + "_" + std::to_string(r));
                LshParams p; p.n=n; p.dimension=d; p.tables=T; p.hashes_per_table=k; p.bucket_width=w; p.seed=seed+r; p.coord_bits=coord; p.projection_bits=proj;
                SetupOptions so; so.database_path="synthetic"; so.output_dir=snap; so.params=p;
                WallTimer st; st.start();
                auto sr = lsh_setup_run(so);
                double setup_sec = st.seconds();
                setup_times.push_back(setup_sec);
                init_param_bounds(p);
                auto bounds = compute_bounds(p);
                auto db = load_vectors_text(path_join(snap, "prover_state/database.txt"), p.n, p.dimension);
                auto query = generate_query_for_mode(p, db, query_mode, static_cast<u64>(r));
                std::string qpath = path_join(snap, "query.txt");
                write_query_text(qpath, query);
                ExactDistanceInfo exact = exact_distance_scan(db, query, tau);
                u64 collision_tables = direct_lsh_collision_tables(db, query, p, bounds);
                QueryOptions qo; qo.snapshot_dir=snap; qo.query_path=qpath; qo.proof_out=path_join(snap, "query_proof.json");
                WallTimer qt; qt.start();
                auto qr = lsh_query_run(qo);
                double query_sec = qt.seconds();
                query_times.push_back(query_sec);
                out << "{\"record\":\"raw\",\"benchmark\":\"lsh_farness\",\"case_index\":" << case_idx
                    << ",\"rep\":" << r
                    << ",\"cold_start\":" << (r == 0 ? "true" : "false")
                    << ",\"setup_ok\":" << (sr.ok?"true":"false")
                    << ",\"query_ok\":" << (qr.ok?"true":"false")
                    << ",\"N\":" << n << ",\"d\":" << d << ",\"T\":" << T << ",\"k\":" << k << ",\"w\":" << w
                    << ",\"seed\":" << (seed+r)
                    << ",\"query_mode\":\"" << json_escape(query_mode) << "\""
                    << ",\"setup_wall_clock_sec\":" << setup_sec
                    << ",\"query_wall_clock_sec\":" << query_sec
                    << ",\"C_V_bytes\":" << file_size(path_join(snap, "commitments/C_V.artifact"))
                    << ",\"total_C_Y_bytes\":";
                u64 cy = 0, cl = 0, op = 0;
                for (long long t = 0; t < T; ++t) {
                    cy += file_size(path_join(snap, "commitments/C_Y_" + std::to_string(t) + ".artifact"));
                    cl += file_size(path_join(snap, "commitments/C_L_" + std::to_string(t) + ".artifact"));
                    op += file_size(path_join(snap, "openings/C_L_" + std::to_string(t) + ".query.artifact"));
                }
                out << cy
                    << ",\"total_C_L_bytes\":" << cl
                    << ",\"setup_proof_bytes\":" << file_size(path_join(snap, "setup_proof.json"))
                    << ",\"query_proof_bytes\":" << file_size(path_join(snap, "query_proof.json"))
                    << ",\"total_opening_proof_bytes\":" << op
                    << ",\"direct_lsh_collision_tables\":" << collision_tables
                    << ",\"minimum_exact_distance\":" << exact.min_distance
                    << ",\"nearest_vector_index\":" << exact.nearest_index
                    << ",\"ball_empty_for_tau\":" << (exact.ball_empty ? "true" : "false")
                    << ",\"logical_polynomial_openings\":" << T
                    << ",\"physical_polynomial_opening_proofs\":" << T
                    << "}\n";
                out.flush();
            }
            out << "{\"record\":\"summary\",\"benchmark\":\"lsh_farness\",\"case_index\":" << case_idx
                << ",\"repetitions\":" << reps
                << ",\"N\":" << n << ",\"d\":" << d << ",\"T\":" << T << ",\"k\":" << k << ",\"w\":" << w
                << ",\"query_mode\":\"" << json_escape(query_mode) << "\""
                << ",\"setup_mean_sec\":" << mean_value(setup_times)
                << ",\"setup_median_sec\":" << median_value(setup_times)
                << ",\"setup_stddev_sec\":" << stddev_value(setup_times)
                << ",\"query_mean_sec\":" << mean_value(query_times)
                << ",\"query_median_sec\":" << median_value(query_times)
                << ",\"query_stddev_sec\":" << stddev_value(query_times)
                << "}\n";
            out.flush();
        }
        rr.ok = true; rr.message = "benchmark complete";
    } catch (const std::exception &e) { rr.ok = false; rr.message = e.what(); }
    return rr;
}

bool lsh_parse_setup_args(int argc, char **argv, SetupOptions &opts, std::string &err) {
    std::map<std::string,std::string> a;
    for (int i=1;i<argc;i+=2) { if (i+1>=argc) { err="missing value for "+std::string(argv[i]); return false; } a[argv[i]]=argv[i+1]; }
    auto req=[&](const char *k)->std::string{ auto it=a.find(k); if(it==a.end()) throw std::runtime_error(std::string("missing ")+k); return it->second; };
    try {
        opts.database_path=req("--database"); opts.output_dir=req("--output-dir"); opts.json_log_path=a["--json-log"];
        opts.params.n=std::stoull(req("--n")); opts.params.dimension=std::stoull(req("--dimension")); opts.params.tables=std::stoull(req("--tables")); opts.params.hashes_per_table=std::stoull(req("--hashes-per-table")); opts.params.bucket_width=std::stoll(req("--bucket-width")); opts.params.seed=std::stoull(req("--seed"));
        if(a.count("--coord-bits")) opts.params.coord_bits=std::stoul(a["--coord-bits"]); if(a.count("--projection-bits")) opts.params.projection_bits=std::stoul(a["--projection-bits"]); if(a.count("--distribution")) opts.distribution=a["--distribution"];
    } catch (const std::exception &e) { err=e.what(); return false; }
    return true;
}

bool lsh_parse_query_args(int argc, char **argv, QueryOptions &opts, std::string &err) {
    std::map<std::string,std::string> a; for(int i=1;i<argc;i+=2){ if(i+1>=argc){err="missing value"; return false;} a[argv[i]]=argv[i+1]; }
    if(!a.count("--snapshot-dir")||!a.count("--query")||!a.count("--proof-out")){ err="missing required argument"; return false; }
    opts.snapshot_dir=a["--snapshot-dir"]; opts.query_path=a["--query"]; opts.proof_out=a["--proof-out"]; opts.json_log_path=a["--json-log"]; return true;
}

bool lsh_parse_verify_setup_args(int argc, char **argv, VerifySetupOptions &opts, std::string &err) {
    std::map<std::string,std::string> a; for(int i=1;i<argc;i+=2){ if(i+1>=argc){err="missing value"; return false;} a[argv[i]]=argv[i+1]; }
    if(!a.count("--snapshot-dir")||!a.count("--proof")){ err="missing required argument"; return false; }
    opts.snapshot_dir=a["--snapshot-dir"]; opts.proof_path=a["--proof"]; return true;
}

bool lsh_parse_verify_query_args(int argc, char **argv, VerifyQueryOptions &opts, std::string &err) {
    std::map<std::string,std::string> a; for(int i=1;i<argc;i+=2){ if(i+1>=argc){err="missing value"; return false;} a[argv[i]]=argv[i+1]; }
    if(!a.count("--snapshot-dir")||!a.count("--query")||!a.count("--proof")){ err="missing required argument"; return false; }
    opts.snapshot_dir=a["--snapshot-dir"]; opts.query_path=a["--query"]; opts.proof_path=a["--proof"]; return true;
}

bool lsh_parse_bench_args(int argc, char **argv, BenchOptions &opts, std::string &err) {
    std::map<std::string,std::string> a; for(int i=1;i<argc;i+=2){ if(i+1>=argc){err="missing value"; return false;} a[argv[i]]=argv[i+1]; }
    if(!a.count("--config")||!a.count("--output")){ err="missing required argument"; return false; }
    opts.config_path=a["--config"]; opts.output_path=a["--output"]; return true;
}

std::string lsh_usage_setup(const char *argv0) { return std::string("Usage: ")+argv0+" --database <path|synthetic> --n <N> --dimension <d> --tables <T> --hashes-per-table <k> --bucket-width <w> --seed <seed> --output-dir <dir> --json-log <path>\n"; }
std::string lsh_usage_query(const char *argv0) { return std::string("Usage: ")+argv0+" --snapshot-dir <dir> --query <path> --proof-out <path> --json-log <path>\n"; }
std::string lsh_usage_verify_setup(const char *argv0) { return std::string("Usage: ")+argv0+" --snapshot-dir <dir> --proof <path>\n"; }
std::string lsh_usage_verify_query(const char *argv0) { return std::string("Usage: ")+argv0+" --snapshot-dir <dir> --query <path> --proof <path>\n"; }
std::string lsh_usage_bench(const char *argv0) { return std::string("Usage: ")+argv0+" --config <path> --output <artifacts.jsonl>\n"; }

int lsh_tests_run() {
    int failed = 0;
    auto check = [&](bool cond, const char *name) { if (!cond) { std::cerr << "FAIL " << name << "\n"; ++failed; } else std::cerr << "PASS " << name << "\n"; };
    check(floor_div_q(7,4)==1 && floor_div_s(7,4)==3, "positive floor division");
    check(floor_div_q(-8,4)==-2 && floor_div_s(-8,4)==0, "negative divisible floor division");
    check(floor_div_q(-7,4)==-2 && floor_div_s(-7,4)==1, "negative nondivisible floor division");
    check(floor_div_s(0,4)==0 && floor_div_s(3,4)==3 && floor_div_s(-1,4)==3, "boundary remainders");
    check(inner_product_projection(std::vector<i64>{1,-2,3}, std::vector<i64>{4,5,-6}) == -24, "projection-vector inner product");
    LshParams p; p.n=4; p.dimension=3; p.tables=2; p.hashes_per_table=2; p.bucket_width=8; p.seed=9; init_param_bounds(p);
    auto b=compute_bounds(p); check(b.valid, "encoding bounds valid");
    auto db=generate_vectors(p,"uniform"); auto db2=generate_vectors(p,"uniform"); check(db == db2, "deterministic synthetic database");
    auto proj=make_projections(p); auto proj2=make_projections(p);
    check(proj[0][0].b == proj2[0][0].b && proj[0][0].r == proj2[0][0].r, "deterministic LSH projections");
    LshParams golden; golden.n=1; golden.dimension=4; golden.tables=1; golden.hashes_per_table=4;
    golden.bucket_width=32768; golden.seed=7; golden.coord_bits=8; golden.projection_bits=8; init_param_bounds(golden);
    auto golden_proj=make_projections(golden);
    check(golden_proj[0][0].r == std::vector<i64>({-91,-6,-83,68}) && golden_proj[0][0].b == 30356 &&
          golden_proj[0][1].r == std::vector<i64>({-63,44,81,-124}) && golden_proj[0][1].b == 25822 &&
          golden_proj[0][2].r == std::vector<i64>({-69,-47,127,-54}) && golden_proj[0][2].b == 31563 &&
          golden_proj[0][3].r == std::vector<i64>({118,-53,-115,-16}) && golden_proj[0][3].b == 10303,
          "Python/C++ integer-uniform projection parity golden");
    auto labels=compute_labels(db,proj,p,b); auto labels2=compute_labels(db2,proj2,p,b); check(labels == labels2, "deterministic LSH labels");
    std::set<std::string> packed;
    bool injective = true;
    u128 base = 4;
    for (u128 a = 0; a < 3; ++a) {
        for (u128 c = 0; c < 3; ++c) {
            std::string s = uint128_to_string(a + c * base);
            if (!packed.insert(s).second) injective = false;
        }
    }
    check(injective && packed.size() == 9, "composite-label encoding injective in supported range");
    auto poly=characteristic_poly(labels[0]);
    bool roots=true; for(auto &y: labels[0]) if(!eval_poly(poly,y).isZero()) roots=false; check(roots,"characteristic polynomial roots");
    std::vector<F> dup_roots{field_from_i128(5), field_from_i128(5), field_from_i128(9)};
    auto dup_poly = characteristic_poly(dup_roots);
    check(eval_poly(dup_poly, field_from_i128(5)).isZero() && eval_poly(dup_poly, field_from_i128(9)).isZero(), "duplicate labels are repeated roots");
    bool found_nonmember = false;
    for (i64 c = 1000; c < 1100; ++c) {
        F non = field_from_i128(c);
        bool inserted = false;
        for (const F &y : labels[0]) if (y == non) inserted = true;
        if (!inserted && !eval_poly(poly, non).isZero()) { found_nonmember = true; break; }
    }
    check(found_nonmember, "nonmember evaluation nonzero");
    return failed ? 1 : 0;
}
