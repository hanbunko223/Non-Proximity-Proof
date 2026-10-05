#include "lsh_farness.hpp"
#include <iostream>
#include <mcl/bls12_381.hpp>

int main(int argc, char **argv) {
    initPairing(mcl::BLS12_381);
    std::string err;
#ifdef LSH_TOOL_SETUP
    SetupOptions opts;
    if (!lsh_parse_setup_args(argc, argv, opts, err)) { std::cerr << err << "\n" << lsh_usage_setup(argv[0]); return 2; }
    auto r = lsh_setup_run(opts);
#elif defined(LSH_TOOL_QUERY)
    QueryOptions opts;
    if (!lsh_parse_query_args(argc, argv, opts, err)) { std::cerr << err << "\n" << lsh_usage_query(argv[0]); return 2; }
    auto r = lsh_query_run(opts);
#elif defined(LSH_TOOL_QUERY_PARALLEL)
    QueryOptions opts;
    if (!lsh_parse_query_args(argc, argv, opts, err)) { std::cerr << err << "\n" << lsh_usage_query(argv[0]); return 2; }
    auto r = lsh_query_parallel_run(opts);
#elif defined(LSH_TOOL_VERIFY_SETUP)
    VerifySetupOptions opts;
    if (!lsh_parse_verify_setup_args(argc, argv, opts, err)) { std::cerr << err << "\n" << lsh_usage_verify_setup(argv[0]); return 2; }
    auto r = lsh_verify_setup_run(opts);
#elif defined(LSH_TOOL_VERIFY_QUERY)
    VerifyQueryOptions opts;
    if (!lsh_parse_verify_query_args(argc, argv, opts, err)) { std::cerr << err << "\n" << lsh_usage_verify_query(argv[0]); return 2; }
    auto r = lsh_verify_query_run(opts);
#elif defined(LSH_TOOL_BENCH)
    BenchOptions opts;
    if (!lsh_parse_bench_args(argc, argv, opts, err)) { std::cerr << err << "\n" << lsh_usage_bench(argv[0]); return 2; }
    auto r = lsh_bench_run(opts);
#elif defined(LSH_TOOL_TESTS)
    return lsh_tests_run();
#else
    std::cerr << "unknown LSH tool build\n";
    return 2;
#endif
#if !defined(LSH_TOOL_TESTS)
    if (!r.ok) { std::cerr << r.message << "\n"; return 1; }
#endif
    return 0;
}
