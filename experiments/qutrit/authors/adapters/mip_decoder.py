"""Run the integer-program decoder of Spencer et al. (arXiv:2510.06495) on a batch of syndromes.

    python mip_decoder.py <checkout> <problem.json> <syndromes> <corrections>

Their file is a script that decodes an example when imported, so only the class is loaded.
"""

import ast
import contextlib
import json
import sys
import time
from pathlib import Path

import mip
import numpy as np
import scipy.sparse


def main() -> None:
    checkout, problem_path, syndromes_path, corrections_path = sys.argv[1:]
    tree = ast.parse((Path(checkout) / "DecodeQuditMIP.py").read_text())
    tree.body = [node for node in tree.body if getattr(node, "name", "") == "MIP_decoder"]
    names = {"np": np, "mip": mip, "time": time, "scipy": scipy}
    exec(compile(tree, "DecodeQuditMIP.py", "exec"), names)

    problem = json.loads(Path(problem_path).read_text())
    raw = np.frombuffer(Path(syndromes_path).read_bytes(), dtype=np.uint8)
    syndromes = raw.reshape(-1, problem["nodes"])
    matrix = np.zeros((problem["nodes"], len(problem["edges"])), dtype=int)
    for edge, (tail, head) in enumerate(problem["edges"]):
        matrix[tail, edge], matrix[head, edge] = 1, 2
    # They take the probability of each nonzero power, which is half of ours.
    rates = np.full(matrix.shape[1], problem["p"] / 2)
    decoder = names["MIP_decoder"](matrix, rates, qudit=3)
    start = time.perf_counter()
    with contextlib.redirect_stdout(sys.stderr):
        solutions = [decoder.decode(syndrome)[0] for syndrome in syndromes]
    seconds = time.perf_counter() - start
    corrections = (np.rint(np.stack(solutions)) % 3).astype(np.uint8)
    Path(corrections_path).write_bytes(corrections.tobytes())
    print(json.dumps({"seconds": seconds}))


if __name__ == "__main__":
    main()
