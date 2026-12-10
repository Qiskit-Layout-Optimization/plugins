#include "glasgow.h"

#include <gss/formats/input_graph.hh>
#include <gss/homomorphism.hh>
#include <gss/restarts.hh>
#include <gss/timeout.hh>

#include "layout_problem.hh"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using std::size_t;

namespace
{
    auto configure_objective_limits(
        gss::HomomorphismObjective & objective,
        int64_t first_call_limit,
        int64_t after_call_limit,
        int64_t max_trials,
        unsigned long long default_max_trials) -> void
    {
        if (first_call_limit >= 0)
            objective.first_solution_call_limit = static_cast<unsigned long long>(first_call_limit);
        if (after_call_limit >= 0)
            objective.after_solution_call_limit = static_cast<unsigned long long>(after_call_limit);
        if (max_trials >= 0)
            objective.max_solution_trials = static_cast<unsigned long long>(max_trials);
        else
            objective.max_solution_trials = default_max_trials;
    }

    // Minimum-cost search with a restarting rescue pass, used by every layout search.
    //
    // Pass 1 orders candidate values by immediate cost, without restarts, over the full call
    // budget. On most instances it dives straight to the best mapping it will find.
    //
    // It can fail on targets with dead hardware: one bad early decision can consume the whole
    // budget. On a routed 36-qubit dj circuit it spent all 30M calls (~272 s) without finding
    // any mapping that avoids dead couplers, while Glasgow's default Luby restarts with biased
    // (not cost-ordered) value ordering solved the same problem in 32 ms. Restarts are worse on
    // clean instances, though: on IBM Nighthawk they lost to the cost-ordered dive on most
    // dead-free placements. So pass 2, the restarting search bounded by the best mapping so
    // far, runs only when pass 1 leaves nothing that avoids dead hardware and has not proved
    // that no mapping exists.
    //
    // ``time_limit`` (whole seconds, 0 for none) is one deadline shared by both passes. When it
    // expires the best mapping found so far is still returned and ``timed_out`` is set, so the
    // caller can fall back to VF2 if there is no mapping.
    struct SearchClock
    {
        std::chrono::steady_clock::time_point deadline;
        bool limited = false;
        bool timed_out = false;

        explicit SearchClock(int64_t time_limit_seconds) :
            deadline(std::chrono::steady_clock::now() + std::chrono::seconds{std::max<int64_t>(time_limit_seconds, 0)}),
            limited(time_limit_seconds > 0)
        {
        }

        // Whole seconds left, rounded up; nullopt when the deadline has passed.
        auto remaining() const -> std::optional<std::chrono::seconds>
        {
            if (! limited)
                return std::chrono::seconds{0};
            const auto left = deadline - std::chrono::steady_clock::now();
            if (left <= std::chrono::steady_clock::duration::zero())
                return std::nullopt;
            return std::chrono::ceil<std::chrono::seconds>(left);
        }
    };

    auto solve_with_rescue(
        const InputGraph & pattern_graph,
        const InputGraph & target_graph,
        const gss::HomomorphismObjective & objective,
        std::optional<double> incumbent,
        int64_t first_call_limit,
        int64_t after_call_limit,
        int64_t max_trials,
        unsigned long long default_max_trials,
        SearchClock & clock) -> gss::HomomorphismResult
    {
        const auto run_pass = [&](bool cost_ordered, std::optional<double> upper_bound) {
            gss::HomomorphismParams params;
            // remaining() is checked by the caller before every pass.
            params.timeout = std::make_shared<gss::Timeout>(*clock.remaining());
            params.n_threads = 1;
            params.injectivity = gss::Injectivity::Injective;
            params.induced = false;
            gss::HomomorphismObjective pass_objective = objective;
            if (cost_ordered) {
                params.restarts_schedule = std::make_unique<gss::NoRestartsSchedule>();
                pass_objective.order_values_by_cost = true;
            }
            else {
                params.restarts_schedule = std::make_unique<gss::LubyRestartsSchedule>(
                    gss::LubyRestartsSchedule::default_multiplier);
                pass_objective.order_values_by_cost = false;
            }
            configure_objective_limits(
                pass_objective, first_call_limit, after_call_limit, max_trials, default_max_trials);
            pass_objective.initial_upper_bound = upper_bound;
            params.objective = std::move(pass_objective);
            auto pass_result = gss::solve_homomorphism_problem(pattern_graph, target_graph, params);
            if (params.timeout->aborted())
                clock.timed_out = true;
            return pass_result;
        };

        if (! clock.remaining()) {
            clock.timed_out = true;
            return gss::HomomorphismResult{};
        }
        auto result = run_pass(true, incumbent);
        const std::optional<double> best = result.mapping.empty() ? incumbent : result.objective_value;
        if (best && *best < dead_operation_cost)
            return result;
        if (result.mapping.empty() && result.complete)
            return result;
        if (! clock.remaining()) {
            clock.timed_out = true;
            return result;
        }

        auto rescued = run_pass(false, best);
        if (! rescued.mapping.empty())
            return rescued;
        return result;
    }

    auto solve_average_mapping(
        QkDag * dag,
        QkTarget * target_handle,
        subgraph_vec mapping,
        bool post_layout,
        bool strict_direction,
        int64_t first_call_limit,
        int64_t after_call_limit,
        int64_t max_trials,
        SearchClock & clock) -> bool
    {
        AverageInteractionData interactions;
        AverageTargetData target;
        if (! build_average_interactions(dag, interactions)
            || ! build_average_target_data(target_handle, target, strict_direction))
            return false;
        if (interactions.num_qubits > target.num_qubits)
            return false;

        std::vector<uint32_t> pattern_to_virtual;
        for (uint32_t q = 0; q < interactions.num_qubits; ++q)
            if (interactions.coupled[q])
                pattern_to_virtual.push_back(q);

        std::vector<uint32_t> virtual_to_physical(
            interactions.num_qubits, std::numeric_limits<uint32_t>::max());

        if (! pattern_to_virtual.empty()) {
            // Qiskit's average VF2 graph remains directed even when strict_direction=False; only
            // the target directionality is loosened.
            InputGraph pattern_graph(static_cast<int>(pattern_to_virtual.size()), false, false, true);
            InputGraph target_graph(static_cast<int>(target.num_qubits), false, false, true);
            std::vector<int> virtual_to_pattern(interactions.num_qubits, -1);
            for (size_t p = 0; p < pattern_to_virtual.size(); ++p)
                virtual_to_pattern[pattern_to_virtual[p]] = static_cast<int>(p);

            unsigned long long pattern_edges = 0;
            for (uint32_t left = 0; left < interactions.num_qubits; ++left) {
                if (! interactions.coupled[left])
                    continue;
                for (uint32_t right = 0; right < interactions.num_qubits; ++right) {
                    if (left == right || ! interactions.coupled[right])
                        continue;
                    if (interactions.two_count[matrix_index(interactions.num_qubits, left, right)] == 0)
                        continue;
                    pattern_graph.add_directed_edge(
                        virtual_to_pattern[left], virtual_to_pattern[right], "");
                    ++pattern_edges;
                }
            }

            unsigned long long target_edges = 0;
            for (uint32_t left = 0; left < target.num_qubits; ++left) {
                for (uint32_t right = 0; right < target.num_qubits; ++right) {
                    if (left == right)
                        continue;
                    if (target.two_present[matrix_index(target.num_qubits, left, right)]) {
                        target_graph.add_directed_edge(static_cast<int>(left), static_cast<int>(right), "");
                        ++target_edges;
                    }
                }
            }

            gss::HomomorphismObjective objective;
            objective.vertex_cost = [&](unsigned pattern_vertex, unsigned physical) {
                const uint32_t virtual_qubit = pattern_to_virtual.at(pattern_vertex);
                return static_cast<double>(interactions.one_count[virtual_qubit])
                    * target.one_cost.at(physical);
            };
            objective.pair_allowed = [&](unsigned p, unsigned q, unsigned physical_p, unsigned physical_q) {
                if (p == q)
                    return true;
                const uint32_t virtual_p = pattern_to_virtual.at(p);
                const uint32_t virtual_q = pattern_to_virtual.at(q);
                for (const auto [vs, vt, ps, pt] : {
                         std::tuple{virtual_p, virtual_q, uint32_t(physical_p), uint32_t(physical_q)},
                         std::tuple{virtual_q, virtual_p, uint32_t(physical_q), uint32_t(physical_p)}}) {
                    if (interactions.two_count[matrix_index(interactions.num_qubits, vs, vt)] > 0
                        && ! target.two_present[matrix_index(target.num_qubits, ps, pt)])
                        return false;
                }
                return true;
            };
            objective.pair_cost = [&](unsigned p, unsigned q, unsigned physical_p, unsigned physical_q) {
                if (p == q)
                    return 0.0;
                const uint32_t virtual_p = pattern_to_virtual.at(p);
                const uint32_t virtual_q = pattern_to_virtual.at(q);
                double score = 0.0;
                for (const auto [vs, vt, ps, pt] : {
                         std::tuple{virtual_p, virtual_q, uint32_t(physical_p), uint32_t(physical_q)},
                         std::tuple{virtual_q, virtual_p, uint32_t(physical_q), uint32_t(physical_p)}}) {
                    const uint64_t count = interactions.two_count[
                        matrix_index(interactions.num_qubits, vs, vt)];
                    if (count > 0)
                        score += static_cast<double>(count)
                            * target.two_cost[matrix_index(target.num_qubits, ps, pt)];
                }
                return score;
            };

            std::optional<double> incumbent;
            if (post_layout) {
                std::vector<uint32_t> identity(interactions.num_qubits);
                for (uint32_t q = 0; q < interactions.num_qubits; ++q)
                    identity[q] = q;
                incumbent = average_score_for_mapping(interactions, target, pattern_to_virtual, identity);
            }

            const auto result = solve_with_rescue(pattern_graph, target_graph, objective, incumbent,
                first_call_limit, after_call_limit, max_trials, 15 + std::max(pattern_edges, target_edges), clock);
            if (result.mapping.empty())
                return false;
            for (const auto & [pattern_vertex, physical] : result.mapping) {
                if (pattern_vertex < 0 || static_cast<size_t>(pattern_vertex) >= pattern_to_virtual.size()
                    || physical < 0 || static_cast<uint32_t>(physical) >= target.num_qubits)
                    return false;
                virtual_to_physical[pattern_to_virtual[pattern_vertex]] = static_cast<uint32_t>(physical);
            }
        }
        else if (post_layout)
            return false;

        if (! map_average_free_qubits(interactions, target, virtual_to_physical))
            return false;
        for (uint32_t q = 0; q < interactions.num_qubits; ++q)
            mapping[q] = virtual_to_physical[q];
        return true;
    }

    auto solve_exact_post_mapping(
        QkDag * dag,
        QkTarget * target_handle,
        subgraph_vec mapping,
        int64_t first_call_limit,
        int64_t after_call_limit,
        int64_t max_trials,
        SearchClock & clock) -> bool
    {
        ExactInteractionData interactions;
        ExactTargetData target;
        if (! build_exact_interactions(dag, interactions)
            || ! build_exact_target_data(target_handle, interactions, target))
            return false;
        if (interactions.num_qubits > target.num_qubits)
            return false;

        std::vector<uint32_t> pattern_to_virtual;
        unsigned uncoupled_count = 0;
        for (uint32_t q = 0; q < interactions.num_qubits; ++q) {
            if (interactions.coupled[q])
                pattern_to_virtual.push_back(q);
            else if (! interactions.one_uses[q].empty()) {
                ++uncoupled_count;
                pattern_to_virtual.push_back(q);
            }
        }
        // This is the same deliberate bailout as vf2_layout_pass_exact().
        if (uncoupled_count > 1)
            return false;

        std::vector<uint32_t> virtual_to_physical(
            interactions.num_qubits, std::numeric_limits<uint32_t>::max());

        if (! pattern_to_virtual.empty()) {
            InputGraph pattern_graph(static_cast<int>(pattern_to_virtual.size()), false, false, true);
            InputGraph target_graph(static_cast<int>(target.num_qubits), false, false, true);
            std::vector<int> virtual_to_pattern(interactions.num_qubits, -1);
            for (size_t p = 0; p < pattern_to_virtual.size(); ++p)
                virtual_to_pattern[pattern_to_virtual[p]] = static_cast<int>(p);

            unsigned long long pattern_edges = 0;
            for (uint32_t left = 0; left < interactions.num_qubits; ++left) {
                if (virtual_to_pattern[left] < 0)
                    continue;
                for (uint32_t right = 0; right < interactions.num_qubits; ++right) {
                    if (left == right || virtual_to_pattern[right] < 0)
                        continue;
                    if (interactions.two_uses[matrix_index(interactions.num_qubits, left, right)].empty())
                        continue;
                    pattern_graph.add_directed_edge(
                        virtual_to_pattern[left], virtual_to_pattern[right], "");
                    ++pattern_edges;
                }
            }

            unsigned long long target_edges = 0;
            for (uint32_t left = 0; left < target.num_qubits; ++left) {
                for (uint32_t right = 0; right < target.num_qubits; ++right) {
                    if (left == right)
                        continue;
                    if (target.structural_edge[matrix_index(target.num_qubits, left, right)]) {
                        target_graph.add_directed_edge(static_cast<int>(left), static_cast<int>(right), "");
                        ++target_edges;
                    }
                }
            }

            gss::HomomorphismObjective objective;
            objective.vertex_allowed = [&](unsigned p, unsigned physical) {
                const uint32_t virtual_q = pattern_to_virtual.at(p);
                return exact_instruction_score(
                    interactions.one_uses[virtual_q], target.one_costs.at(physical)).has_value();
            };
            objective.vertex_cost = [&](unsigned p, unsigned physical) {
                const uint32_t virtual_q = pattern_to_virtual.at(p);
                return exact_instruction_score(
                    interactions.one_uses[virtual_q], target.one_costs.at(physical)).value_or(0.0);
            };
            objective.pair_allowed = [&](unsigned p, unsigned q, unsigned physical_p, unsigned physical_q) {
                if (p == q)
                    return true;
                const uint32_t virtual_p = pattern_to_virtual.at(p);
                const uint32_t virtual_q = pattern_to_virtual.at(q);
                for (const auto [vs, vt, ps, pt] : {
                         std::tuple{virtual_p, virtual_q, uint32_t(physical_p), uint32_t(physical_q)},
                         std::tuple{virtual_q, virtual_p, uint32_t(physical_q), uint32_t(physical_p)}}) {
                    const auto & uses = interactions.two_uses[
                        matrix_index(interactions.num_qubits, vs, vt)];
                    if (! uses.empty()
                        && ! exact_instruction_score(
                            uses, target.two_costs[matrix_index(target.num_qubits, ps, pt)]))
                        return false;
                }
                return true;
            };
            objective.pair_cost = [&](unsigned p, unsigned q, unsigned physical_p, unsigned physical_q) {
                if (p == q)
                    return 0.0;
                const uint32_t virtual_p = pattern_to_virtual.at(p);
                const uint32_t virtual_q = pattern_to_virtual.at(q);
                double score = 0.0;
                for (const auto [vs, vt, ps, pt] : {
                         std::tuple{virtual_p, virtual_q, uint32_t(physical_p), uint32_t(physical_q)},
                         std::tuple{virtual_q, virtual_p, uint32_t(physical_q), uint32_t(physical_p)}}) {
                    const auto & uses = interactions.two_uses[
                        matrix_index(interactions.num_qubits, vs, vt)];
                    if (uses.empty())
                        continue;
                    score += exact_instruction_score(
                        uses, target.two_costs[matrix_index(target.num_qubits, ps, pt)]).value_or(0.0);
                }
                return score;
            };

            std::vector<uint32_t> identity(interactions.num_qubits);
            for (uint32_t q = 0; q < interactions.num_qubits; ++q)
                identity[q] = q;
            const std::optional<double> incumbent = exact_score_for_mapping(
                interactions, target, pattern_to_virtual, identity);

            const auto result = solve_with_rescue(pattern_graph, target_graph, objective, incumbent,
                first_call_limit, after_call_limit, max_trials, 15 + std::max(pattern_edges, target_edges), clock);
            if (result.mapping.empty())
                return false;
            for (const auto & [pattern_vertex, physical] : result.mapping) {
                if (pattern_vertex < 0 || static_cast<size_t>(pattern_vertex) >= pattern_to_virtual.size()
                    || physical < 0 || static_cast<uint32_t>(physical) >= target.num_qubits)
                    return false;
                virtual_to_physical[pattern_to_virtual[pattern_vertex]] = static_cast<uint32_t>(physical);
            }
        }
        else
            return false;

        if (! map_exact_idle_qubits(interactions, target.num_qubits, virtual_to_physical))
            return false;
        for (uint32_t q = 0; q < interactions.num_qubits; ++q)
            mapping[q] = virtual_to_physical[q];
        return true;
    }
}

bool glasgow_score(
    QkDag * dag,
    QkTarget * target_handle,
    const int64_t * virtual_to_physical_in,
    bool strict_direction,
    bool exact,
    double * score_out)
{
    // Score a complete layout with the same objective the search minimises, so a layout found
    // by another pass (VF2's, after a timeout) can be compared with Glasgow's best one.
    try {
        const uint32_t n = qk_dag_num_qubits(dag);
        std::vector<uint32_t> virtual_to_physical(n);
        for (uint32_t q = 0; q < n; ++q)
            virtual_to_physical[q] = virtual_to_physical_in[q] < 0
                ? std::numeric_limits<uint32_t>::max() : static_cast<uint32_t>(virtual_to_physical_in[q]);

        std::optional<double> score;
        if (exact) {
            ExactInteractionData interactions;
            ExactTargetData target;
            if (! build_exact_interactions(dag, interactions)
                || ! build_exact_target_data(target_handle, interactions, target))
                return false;
            std::vector<uint32_t> pattern_to_virtual;
            for (uint32_t q = 0; q < interactions.num_qubits; ++q)
                if (interactions.coupled[q] || ! interactions.one_uses[q].empty())
                    pattern_to_virtual.push_back(q);
            score = exact_score_for_mapping(interactions, target, pattern_to_virtual, virtual_to_physical);
        }
        else {
            AverageInteractionData interactions;
            AverageTargetData target;
            if (! build_average_interactions(dag, interactions)
                || ! build_average_target_data(target_handle, target, strict_direction))
                return false;
            std::vector<uint32_t> pattern_to_virtual;
            for (uint32_t q = 0; q < interactions.num_qubits; ++q)
                if (interactions.coupled[q])
                    pattern_to_virtual.push_back(q);
            score = average_score_for_mapping(interactions, target, pattern_to_virtual, virtual_to_physical);
        }
        if (! score)
            return false;
        *score_out = *score;
        return true;
    }
    catch (const std::exception & error) {
        PyErr_SetString(PyExc_RuntimeError, error.what());
        return false;
    }
}

int glasgow_qiskit_import(void)
{
    return qk_import();
}

bool glasgow_mapping(
    QkDag * dag,
    QkTarget * target,
    subgraph_vec mapping,
    bool strict_direction,
    int64_t first_call_limit,
    int64_t after_call_limit,
    int64_t max_trials,
    int64_t time_limit,
    bool * timed_out)
{
    try {
        SearchClock clock(time_limit);
        const bool found = solve_average_mapping(
            dag, target, mapping, false, strict_direction,
            first_call_limit, after_call_limit, max_trials, clock);
        *timed_out = clock.timed_out;
        return found;
    }
    catch (const std::exception & error) {
        PyErr_SetString(PyExc_RuntimeError, error.what());
        return false;
    }
}

bool glasgow_mapping_post(
    QkDag * dag,
    QkTarget * target,
    subgraph_vec mapping,
    bool strict_direction,
    int64_t first_call_limit,
    int64_t after_call_limit,
    int64_t max_trials,
    int64_t time_limit,
    bool * timed_out)
{
    try {
        SearchClock clock(time_limit);
        const bool found = strict_direction
            ? solve_exact_post_mapping(
                dag, target, mapping, first_call_limit, after_call_limit, max_trials, clock)
            : solve_average_mapping(
                dag, target, mapping, true, false,
                first_call_limit, after_call_limit, max_trials, clock);
        *timed_out = clock.timed_out;
        return found;
    }
    catch (const std::exception & error) {
        PyErr_SetString(PyExc_RuntimeError, error.what());
        return false;
    }
}
