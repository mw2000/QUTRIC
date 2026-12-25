# Python 2 has no annotations.
# ruff: noqa: ANN001, ANN201, ANN202
"""Run QTop's hard-decision renormalization decoder on a batch of syndromes, with Python 2.

    python2 qtop.py <checkout> <problem.json> <syndromes> <corrections>

QTop only has planar codes, but its decoder reads the lattice from the code object. `ToricCode`
describes a torus in the same terms. The decoder itself is used as released.
"""

import json
import os
import sys
import time


def main():
    checkout, problem_path, syndromes_path, corrections_path = sys.argv[1:]
    # Their modules import each other both as `src.common` and as `decoders`.
    sys.path[:0] = [checkout, os.path.join(checkout, "src", "decoders")]
    import rg
    from src import common

    with open(problem_path) as file:
        problem = json.load(file)
    with open(syndromes_path, "rb") as file:
        syndromes = bytearray(file.read())
    nodes, edge_count = problem["nodes"], len(problem["edges"])
    code = toric_code(common, problem)
    decoder = rg.HDRG_decoder()
    corrections = bytearray()
    seconds = 0.0
    for first in range(0, len(syndromes), nodes):
        for node in range(nodes):
            charge = common.Charge(Z_charge=syndromes[first + node])
            code.Stabilizers["Z"][node]["charge"] = charge
        for edge in range(edge_count):
            code.Primal.node[edge]["charge"] = common.Charge()
        start = time.time()
        decoder(code)
        seconds += time.time() - start
        # They subtract from the error in place, and the error started as zero.
        left = [code.Primal.node[edge]["charge"]["Z"] for edge in range(edge_count)]
        corrections.extend([-power % 3 for power in left])
    with open(corrections_path, "wb") as file:
        file.write(corrections)
    print(json.dumps({"seconds": seconds}))


def toric_code(common, problem):
    class ToricCode(common.Code):
        def generateColors(self):
            self.colors = {}

        def generateCode(self):
            self.types = ["Z"]
            self.External["Z"] = {}
            checks = self.Stabilizers["Z"] = {}
            for node in range(problem["nodes"]):
                checks[node] = {"data": {}, "charge": common.Charge(), "sides": 4}
            for edge, (tail, head) in enumerate(problem["edges"]):
                self.Primal.add_node(edge, charge=common.Charge())
                # Of the four counts of a check, their first two mean +1 and their last two -1.
                horizontal = edge < problem["nodes"]
                checks[tail]["data"][edge] = 0 if horizontal else 1
                checks[head]["data"][edge] = 2 if horizontal else 3

        def generateDual(self):
            self.Dual["Z"] = common.nx.Graph()
            self.Dual["Z"].add_edges_from(problem["edges"])

    return ToricCode(problem["distance"], 3)


if __name__ == "__main__":
    main()
