aux_source_directory(. vic_src)
list(FILTER vic_src EXCLUDE REGEX "main*")
list(APPEND vic_src timer.cpp)

add_library(vic_lib ${vic_src})
target_include_directories(vic_lib PUBLIC .)

function(add_lsh_tool target define)
    add_executable(${target} main_lsh.cpp)
    target_compile_definitions(${target} PRIVATE ${define})
    target_link_libraries(${target} vic_lib mcl mclbn384_256)
endfunction()

add_lsh_tool(lsh_setup LSH_TOOL_SETUP)
add_lsh_tool(lsh_query LSH_TOOL_QUERY)
add_lsh_tool(lsh_query_p LSH_TOOL_QUERY_PARALLEL)
add_lsh_tool(lsh_verify_setup LSH_TOOL_VERIFY_SETUP)
add_lsh_tool(lsh_verify_query LSH_TOOL_VERIFY_QUERY)
add_lsh_tool(lsh_bench LSH_TOOL_BENCH)
add_lsh_tool(lsh_tests LSH_TOOL_TESTS)

add_executable(jl_kzh_bench main_jl_kzh.cpp)
target_link_libraries(jl_kzh_bench vic_lib mcl mclbn384_256)

enable_testing()
add_test(NAME lsh_tests COMMAND lsh_tests)
set_tests_properties(lsh_tests PROPERTIES WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
