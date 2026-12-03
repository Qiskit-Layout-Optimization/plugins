#include "vf3.h"

// vf3lib relies on its including file for these.
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>

#include <ARGraph.hpp>
#include <FastCheck.hpp>
#include <NodeClassifier.hpp>
#include <ObjectiveMatchingEngine.hpp>
#include <ProbabilityStrategy.hpp>
#include <VF3LightSubState.hpp>
#include <VF3NodeSorter.hpp>

#include "layout_problem.hh"

#include <exception>

namespace
{
    using NodeLabel = int32_t;
    using Graph = vflib::ARGraph<NodeLabel, vflib::Empty>;

    // VF3L (no look-ahead) is vf3lib's recommended variant for sparse graphs, which device
    // coupling maps are.
    using SearchState = vflib::VF3LightSubState<NodeLabel, NodeLabel, vflib::Empty, vflib::Empty>;

    // In-memory unlabelled directed graph. Out-edges must be added in increasing order of their
    // head, because ARGraph looks edges up by binary search.
    class AdjacencyLoader : public vflib::ARGLoader<NodeLabel, vflib::Empty>
    {
        std::vector<std::vector<vflib::nodeID_t>> out;

    public:
        explicit AdjacencyLoader(size_t n) : out(n) {}

        auto add_directed_edge(vflib::nodeID_t from, vflib::nodeID_t to) -> void { out[from].push_back(to); }

        uint32_t NodeCount() const override { return static_cast<uint32_t>(out.size()); }
        NodeLabel GetNodeAttr(vflib::nodeID_t) override { return 0; }
        uint32_t OutEdgeCount(vflib::nodeID_t node) const override
        {
            return static_cast<uint32_t>(out[node].size());
        }
        vflib::nodeID_t GetOutEdge(vflib::nodeID_t node, uint32_t i, vflib::Empty *) override
        {
            return out[node][i];
        }
    };

    auto configure_objective_limits(
        vflib::MatchingObjective & objective,
        int64_t first_call_limit,
        int64_t after_call_limit,
        int64_t max_trials,
        unsigned long long default_max_trials) -> void
    {
        objective.first_solution_call_limit = first_call_limit;
        objective.after_solution_call_limit = after_call_limit;
        objective.max_solution_trials = max_trials >= 0 ? max_trials : static_cast<int64_t>(default_max_trials);
    }

    // Edge-induced (monomorphism) search. Returns an empty solution if nothing beats the bound.
    auto solve(
        AdjacencyLoader & pattern_loader,
        AdjacencyLoader & target_loader,
        const vflib::MatchingObjective & objective) -> vflib::MatchingSolution
    {
        Graph pattern(&pattern_loader);
        Graph target(&target_loader);

        vflib::FastCheck<NodeLabel, NodeLabel, vflib::Empty, vflib::Empty> check(&pattern, &target);
        if (! check.CheckSubgraphIsomorphism())
            return {};

        vflib::NodeClassifier<NodeLabel, vflib::Empty> target_classifier(&target);
        vflib::NodeClassifier<NodeLabel, vflib::Empty> pattern_classifier(&pattern, target_classifier);
        auto pattern_classes = pattern_classifier.GetClasses();
        auto target_classes = target_classifier.GetClasses();

        vflib::VF3NodeSorter<NodeLabel, vflib::Empty, vflib::SubIsoNodeProbability<NodeLabel, vflib::Empty>>
            sorter(&target);
        auto order = sorter.SortNodes(&pattern);

        SearchState initial(&pattern, &target, pattern_classes.data(), target_classes.data(),
            target_classifier.CountClasses(), order.data(), true);
        vflib::ObjectiveMatchingEngine<SearchState> engine(objective);
        engine.FindBestMatching(initial);
        return engine.GetBestMatching();
    }

    auto solve_average_mapping(
        QkDag * dag,
        QkTarget * target_handle,
        subgraph_vec mapping,
        bool post_layout,
        bool strict_direction,
        int64_t first_call_limit,
        int64_t after_call_limit,
        int64_t max_trials) -> bool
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
            AdjacencyLoader pattern_graph(pattern_to_virtual.size());
            AdjacencyLoader target_graph(target.num_qubits);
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
                        virtual_to_pattern[left], virtual_to_pattern[right]);
                    ++pattern_edges;
                }
            }

            unsigned long long target_edges = 0;
            for (uint32_t left = 0; left < target.num_qubits; ++left) {
                for (uint32_t right = 0; right < target.num_qubits; ++right) {
                    if (left == right)
                        continue;
                    if (target.two_present[matrix_index(target.num_qubits, left, right)]) {
                        target_graph.add_directed_edge(left, right);
                        ++target_edges;
                    }
                }
            }

            vflib::MatchingObjective objective;
            objective.order_values_by_cost = true;
            objective.vertex_cost = [&](unsigned pattern_vertex, unsigned physical) {
                const uint32_t virtual_qubit = pattern_to_virtual.at(pattern_vertex);
                return static_cast<double>(interactions.one_count[virtual_qubit])
                    * target.one_cost.at(physical);
            };
            objective.pair_allowed = [&](unsigned p, unsigned q, unsigned physical_p, unsigned physical_q) {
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

            configure_objective_limits(
                objective,
                first_call_limit,
                after_call_limit,
                max_trials,
                15 + std::max(pattern_edges, target_edges));

            if (post_layout) {
                std::vector<uint32_t> identity(interactions.num_qubits);
                for (uint32_t q = 0; q < interactions.num_qubits; ++q)
                    identity[q] = q;
                if (const auto incumbent = average_score_for_mapping(
                        interactions, target, pattern_to_virtual, identity))
                    {
                        objective.initial_upper_bound = *incumbent;
                        objective.has_initial_upper_bound = true;
                    }
            }

            const auto solution = solve(pattern_graph, target_graph, objective);
            if (solution.empty())
                return false;
            for (const auto & [pattern_vertex, physical] : solution)
                virtual_to_physical[pattern_to_virtual[pattern_vertex]] = physical;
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
        int64_t max_trials) -> bool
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
            AdjacencyLoader pattern_graph(pattern_to_virtual.size());
            AdjacencyLoader target_graph(target.num_qubits);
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
                        virtual_to_pattern[left], virtual_to_pattern[right]);
                    ++pattern_edges;
                }
            }

            unsigned long long target_edges = 0;
            for (uint32_t left = 0; left < target.num_qubits; ++left) {
                for (uint32_t right = 0; right < target.num_qubits; ++right) {
                    if (left == right)
                        continue;
                    if (target.structural_edge[matrix_index(target.num_qubits, left, right)]) {
                        target_graph.add_directed_edge(left, right);
                        ++target_edges;
                    }
                }
            }

            vflib::MatchingObjective objective;
            objective.order_values_by_cost = true;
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
            if (const auto incumbent = exact_score_for_mapping(
                    interactions, target, pattern_to_virtual, identity))
                {
                    objective.initial_upper_bound = *incumbent;
                    objective.has_initial_upper_bound = true;
                }
            configure_objective_limits(
                objective, first_call_limit, after_call_limit, max_trials,
                15 + std::max(pattern_edges, target_edges));

            const auto solution = solve(pattern_graph, target_graph, objective);
            if (solution.empty())
                return false;
            for (const auto & [pattern_vertex, physical] : solution)
                virtual_to_physical[pattern_to_virtual[pattern_vertex]] = physical;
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
        return solve_average_mapping(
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
            return solve_exact_post_mapping(
                dag, target, mapping, first_call_limit, after_call_limit, max_trials);
        return solve_average_mapping(
            dag, target, mapping, true, false,
            first_call_limit, after_call_limit, max_trials);
    }
    catch (const std::exception & error) {
        PyErr_SetString(PyExc_RuntimeError, error.what());
        return false;
    }
}
