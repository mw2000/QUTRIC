"""Run the clustering decoder of Bridgeman, Kubica and Vasmer on a batch of syndromes.

    python bridgeman.py <checkout> <problem.json> <syndromes> <corrections>

Their classes are used as released. `build_matching_graph` accepts any matrix whose columns have
one or two nonzero entries, and every column of a toric code has two.
"""

import json
import random
import sys
import time
from pathlib import Path

import numpy as np


def main() -> None:
    checkout, problem_path, syndromes_path, corrections_path = sys.argv[1:]
    sys.path.insert(0, checkout)
    from src.clustering import Clustering
    from src.graph import build_matching_graph

    problem = json.loads(Path(problem_path).read_text())
    raw = Path(syndromes_path).read_bytes()
    syndromes = np.frombuffer(raw, dtype=np.uint8).reshape(-1, problem["nodes"]).astype(np.int32)
    matrix = np.zeros((problem["nodes"], len(problem["edges"])), dtype=np.int32)
    for edge, (tail, head) in enumerate(problem["edges"]):
        matrix[tail, edge], matrix[head, edge] = 1, 2
    graph = build_matching_graph(matrix, problem["p"])
    # Their input/gen_input.py also allows twice the lattice size in growth steps.
    decoder = Clustering(matrix, graph, matrix.shape[1], 3, 2 * problem["distance"])
    random.seed(raw)  # They shuffle the clusters. This makes a rerun repeat the result.
    start = time.perf_counter()
    additions = [decoder.decode(syndrome) for syndrome in syndromes]
    seconds = time.perf_counter() - start
    # They add their result to the error, and we subtract ours from it.
    corrections = (-np.stack(additions) % 3).astype(np.uint8)
    Path(corrections_path).write_bytes(corrections.tobytes())
    print(json.dumps({"seconds": seconds}))


if __name__ == "__main__":
    main()
