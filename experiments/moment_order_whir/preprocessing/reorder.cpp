// Secondary sort of fixed two-means blocks. Reads only the database and
// the base permutation, never a query, cutoff, or nearest-neighbor ID list.
#include "../algorithm/common.hpp"

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    static_assert(sizeof(int) == 4 && N == 1'000'000 && (D == 128 || D == 960));
    vector<P> x(N);
    vector<int> ids(N);
    ifstream rows(argv[1], ios::binary), order(argv[2], ios::binary);
    rows.read(reinterpret_cast<char*>(x.data()), N * D);
    order.read(reinterpret_cast<char*>(ids.data()), N * sizeof(int));
    if (!rows || !order || rows.peek() != EOF || order.peek() != EOF) return 3;
    vector<bool> seen(N);
    for (int i : ids) {
        if (i < 0 || i >= N || seen[i]) return 4;
        seen[i] = true;
    }
    array<int64_t, D> total{};
    for (const auto& row : x)
        for (int j = 0; j < D; ++j) total[j] += row[j];

    // n ||x - mean||^2 up to a common additive constant. All products
    // and partial sums are below 3 * n * D * 255^2 in magnitude.
    vector<int64_t> score(N);
    par(N, [&](int i) {
        int64_t s = 0;
        for (int j = 0; j < D; ++j) {
            const int64_t z = x[i][j];
            s += z * (N * z - 2 * total[j]);
        }
        score[i] = s;
    });
    constexpr int block = 256;
    par((N + block - 1) / block, [&](int b) {
        int first = block * b;
        sort(ids.begin() + first, ids.begin() + min(first + block, N),
             [&](int i, int j) { return pair(score[i], i) < pair(score[j], j); });
    });
    ofstream dst(argv[3], ios::binary);
    dst.write(reinterpret_cast<const char*>(ids.data()), N * sizeof(int));
    dst.close();
    return !dst;
}
