"""Count where weighted growth spends its steps, to rank optimizations in docs/research.md.

    uv run papers/growth_profile.py     # about ten seconds

It also checks that the first growth of every defect equals one round in which all defects grow at
once. That holds for any graph without parallel edges, and only without erasures.
"""

import numpy as np

from qutric.lattice import ToricCode, space_time_edges
from qutric.reference import FULLY_GROWN, DecodingGraph, _SyndromeValidation

SEED = 1601
SHOTS = 400
# Distance, detector layers and error rate, from benchmarks/configs/full.json.
WORKLOADS = [(17, 1, p) for p in (0.001, 0.01, 0.03, 0.05, 0.08, 0.1)]
WORKLOADS += [(9, 10, p) for p in (0.001, 0.01, 0.025)] + [(13, 14, 0.01)]


def main() -> None:
    print("  L layers      p  defects  settled  shots done  steps/defect  size<=16  edges/defect")
    for distance, layers, p in WORKLOADS:
        code = ToricCode(distance)
        edges = space_time_edges(code.primal_edges, code.num_vertices, layers)
        graph = DecodingGraph(layers * code.num_vertices, edges)
        rng = np.random.default_rng([SEED, distance, layers, round(p * 1e6)])
        defects = settled = done = steps = small = grown_edges = 0
        for _ in range(SHOTS):
            syndrome = graph.syndrome_of((rng.random(graph.edge_count) < p).astype(np.uint8))
            if not syndrome.any():
                done += 1
                continue
            run = Recorder(graph, syndrome)
            run.run_weighted(check=False)
            defects += len(run.nodes)
            settled += run.settled_defects()
            done += run.iterations == len(run.nodes)
            steps += run.iterations
            small += sum(size <= 16 for size in run.boundary_sizes)
            grown_edges += sum(support == FULLY_GROWN for support in run.support)
        print(
            f"{distance:3d} {layers:6d} {p:6.3f} {defects / SHOTS:8.1f} {settled / defects:8.1%} "
            f"{done / SHOTS:11.1%} {steps / defects:13.2f} {small / steps:9.2%} "
            f"{grown_edges / defects:13.2f}"
        )


class Recorder(_SyndromeValidation):
    """Notes the boundary size of each cluster that grows, and the state after round one."""

    def __init__(self, graph: DecodingGraph, defects: np.ndarray) -> None:
        super().__init__(graph, defects, np.zeros(graph.edge_count, dtype=np.uint8))
        self.nodes = np.flatnonzero(defects).tolist()
        self.boundary_sizes: list[int] = []

    def grow(self, roots: list[int]) -> list[int]:
        self.boundary_sizes += [len(self.clusters.boundary[root]) for root in roots]
        grown = super().grow(roots)
        if self.iterations == len(self.nodes):
            self.check_round_one()
            roots_now = [self.clusters.find(node) for node in self.nodes]
            self.size_after_round_one = [self.clusters.size[root] for root in roots_now]
            self.odd_after_round_one = [self.clusters.odd[root] for root in roots_now]
        return grown

    def check_round_one(self) -> None:
        defects = self.defects
        expected = [int(defects[u]) + int(defects[v]) for u, v in self.graph.endpoints]
        assert len(self.nodes) == int(defects.sum())
        assert self.support == expected, "round one is not one parallel round"

    def settled_defects(self) -> int:
        """Defects whose cluster was even after round one and never changed again."""
        assert self.iterations >= len(self.nodes), "round one is not over"
        final = [self.clusters.size[self.clusters.find(node)] for node in self.nodes]
        states = zip(self.odd_after_round_one, self.size_after_round_one, final, strict=True)
        return sum(not odd and before == after for odd, before, after in states)


if __name__ == "__main__":
    main()
