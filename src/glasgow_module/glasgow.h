#ifndef GLASGOW_QISKIT_PLUGIN_H
#define GLASGOW_QISKIT_PLUGIN_H

#define QISKIT_PYTHON_EXTENSION

#include <Python.h>
#include <qiskit.h>
#include <stdbool.h>
#include <stdint.h>

typedef uint32_t QISKIT_NODE;
typedef QISKIT_NODE *subgraph_vec;

/* qk_import() has per-compilation-unit state. */
int glasgow_qiskit_import(void);

/*
 * Limits use -1 for Qiskit's ``None``.  ``max_trials == 0`` means unbounded,
 * matching VF2PassConfiguration's normalized legacy semantics.
 * ``time_limit`` is in whole seconds, 0 for none.  ``timed_out`` reports
 * whether the search stopped at that limit rather than finishing.
 */
bool glasgow_mapping(
    QkDag *dag,
    QkTarget *target,
    subgraph_vec mapping,
    bool strict_direction,
    int64_t first_call_limit,
    int64_t after_call_limit,
    int64_t max_trials,
    int64_t time_limit,
    bool *timed_out);

bool glasgow_mapping_post(
    QkDag *dag,
    QkTarget *target,
    subgraph_vec mapping,
    bool strict_direction,
    int64_t first_call_limit,
    int64_t after_call_limit,
    int64_t max_trials,
    int64_t time_limit,
    bool *timed_out);

/*
 * Objective value of a complete layout (virtual index -> physical, -1 for
 * unmapped).  Returns false when the layout is infeasible for the objective.
 */
bool glasgow_score(
    QkDag *dag,
    QkTarget *target,
    const int64_t *virtual_to_physical,
    bool strict_direction,
    bool exact,
    double *score);

#endif
