add_library(segment_tree STATIC
    src/seg_tree_seq.cpp
    src/seg_tree_seq_batch.cpp
    src/seq_tree_par.cpp
    include/batch.h
    include/seg_tree_seq.h
    include/seg_tree_seq_batch.h
    include/seg_tree_par.h
)

target_compile_features(segment_tree PUBLIC cxx_std_17)
target_include_directories(segment_tree PUBLIC include)
target_link_libraries(segment_tree PUBLIC parlay)

add_executable(quick_sort src/main.cpp)
target_link_libraries(quick_sort PRIVATE segment_tree)

if(BUILD_TESTING)
    add_executable(segment_tree_tests tests/segment_tree_tests.cpp)
    target_link_libraries(segment_tree_tests PRIVATE segment_tree)
    foreach(mode seq par batch bseq)
        add_test(NAME segment_tree_${mode} COMMAND segment_tree_tests ${mode})
        set_tests_properties(segment_tree_${mode} PROPERTIES ENVIRONMENT "PARLAY_NUM_THREADS=4")
    endforeach()
endif()
