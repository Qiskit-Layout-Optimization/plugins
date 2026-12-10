#include "vf3.h"

#include "vf3_search.hh"

// After vf3_search.hh, which includes what vf3lib expects from its includer.
#include <VF3LightSubState.hpp>

#include <exception>

namespace
{
    // VF3L (no look-ahead) is vf3lib's recommended variant for sparse graphs, which device
    // coupling maps are.
    using SearchState = vflib::VF3LightSubState<NodeLabel, NodeLabel, vflib::Empty, vflib::Empty>;
}

int vf3_qiskit_import(void)
{
    return qk_import();
}

bool vf3_mapping(
    QkDag * dag,
    QkTarget * target,
    subgraph_vec mapping,
    bool strict_direction,
    int64_t first_call_limit,
    int64_t after_call_limit,
    int64_t max_trials)
{
    try {
        return solve_average_mapping<SearchState>(
            dag, target, mapping, false, strict_direction,
            first_call_limit, after_call_limit, max_trials);
    }
    catch (const std::exception & error) {
        PyErr_SetString(PyExc_RuntimeError, error.what());
        return false;
    }
}

bool vf3_mapping_post(
    QkDag * dag,
    QkTarget * target,
    subgraph_vec mapping,
    bool strict_direction,
    int64_t first_call_limit,
    int64_t after_call_limit,
    int64_t max_trials)
{
    try {
        if (strict_direction)
            return solve_exact_post_mapping<SearchState>(
                dag, target, mapping, first_call_limit, after_call_limit, max_trials);
        return solve_average_mapping<SearchState>(
            dag, target, mapping, true, false,
            first_call_limit, after_call_limit, max_trials);
    }
    catch (const std::exception & error) {
        PyErr_SetString(PyExc_RuntimeError, error.what());
        return false;
    }
}
