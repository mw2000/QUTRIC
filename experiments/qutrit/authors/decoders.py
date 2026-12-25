"""Decoders that run in their original authors' own code, behind our batch interface.

Importing this module adds them to the decoders of `qutric.qutrit.experiments`.

`fetch.py` downloads them. Each runs in a separate process that gets the syndromes and the
decoding graph, never the errors, and returns a full correction. The process has no network and
none of our environment variables, because the code is not ours.
"""

import json
import subprocess
import tempfile
from collections.abc import Callable
from pathlib import Path

import numpy as np
from fetch import FOLDER

from qutric.qutrit.experiments import DECODERS, QutritProblem

ADAPTERS = Path(__file__).parent / "adapters"
PYTHON_3 = FOLDER / "python3/bin/python"
PYTHON_2 = FOLDER / "python2/bin/python"
BP_OSD = FOLDER / "qutrit-decode"


class OtherProcess:
    """A decoder behind one of our adapters. `seconds` is what the last batch took to decode."""

    def __init__(self, *command: str | Path, problem: QutritProblem, p: float) -> None:
        self._command = command
        self._problem = problem
        self._p = p
        self.seconds = 0.0

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            (folder / "syndromes").write_bytes(syndromes.tobytes())
            self._decode(folder)
            corrections = np.frombuffer((folder / "corrections").read_bytes(), dtype=np.uint8)
        return corrections.reshape(len(syndromes), len(self._problem.edges))

    def _decode(self, folder: Path) -> None:
        description = {
            "distance": self._problem.distance,
            "nodes": self._problem.incidence.shape[0],
            "edges": self._problem.edges.tolist(),
            "p": self._p,
        }
        (folder / "problem").write_text(json.dumps(description))
        paths = [folder / name for name in ("problem", "syndromes", "corrections")]
        self.seconds = run_isolated(*self._command, *paths)["seconds"]


class BpOsd(OtherProcess):
    """Belief propagation with ordered statistics, in the Rust program of qutrit-depth5-qldpc.

    The default order 2 and all other settings are its own defaults. Order 0 skips its search for a
    lighter correction. The program returns predicted observables, so the model declares one per
    edge, which makes it return the whole correction.
    """

    def __init__(self, *, problem: QutritProblem, p: float, order: int = 2) -> None:
        super().__init__(BP_OSD, "--osd-order", str(order), problem=problem, p=p)

    def _decode(self, folder: Path) -> None:
        node_count, edge_count = self._problem.incidence.shape
        lines = [
            "TDEM 1",
            f"num_detectors {node_count}",
            f"num_faults {edge_count}",
            f"num_observables {edge_count}",
        ]
        prior = f"{1 - self._p} {self._p / 2} {self._p / 2}"
        for edge, (tail, head) in enumerate(self._problem.edges.tolist()):
            lines.append(f"fault {prior} D{tail}:1 D{head}:2 L{edge}:1")
        (folder / "model").write_text("\n".join(lines) + "\n")
        files = ["--tdem", folder / "model", "--syns", folder / "syndromes"]
        output = ["--out-pred", folder / "corrections", "--json", "--threads", "1"]
        self.seconds = run_isolated(*self._command, *files, *output)["elapsed_ms"] / 1000


class QldpcIntegerProgram:
    """qLDPC's `ILPDecoder` with the HiGHS solver. Run with `uv run --with qldpc[...]`."""

    def __init__(self, problem: QutritProblem) -> None:
        import galois
        import qldpc.decoders.custom

        matrix = galois.GF(3)((problem.incidence.toarray() % 3).astype(np.uint8))
        self._decoder = qldpc.decoders.custom.ILPDecoder(matrix, solver="HIGHS")

    def decode_batch(self, syndromes: np.ndarray) -> np.ndarray:
        return np.stack([self._decoder.decode(row) for row in syndromes]).astype(np.uint8)


def run_isolated(*command: str | Path) -> dict:
    """Run a command without network access, and read the JSON on the last line of its output."""
    environment = {
        "PATH": "/usr/local/bin:/usr/bin:/bin",
        "NODE_NO_WARNINGS": "1",
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
    }
    process = subprocess.run(
        ["unshare", "--map-root-user", "--net", *command],
        env=environment,
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    )
    return json.loads(process.stdout.splitlines()[-1])


def _adapter(interpreter: str | Path, script: str, checkout: str) -> Callable:
    command = (interpreter, ADAPTERS / script, FOLDER / checkout)
    return lambda problem, p: OtherProcess(*command, problem=problem, p=p)


# Each factory takes (problem, p) and returns a decoder with `decode_batch`.
OTHER_AUTHORS: dict[str, Callable] = {
    "bridgeman_clustering": _adapter(PYTHON_3, "bridgeman.py", "qudit-single-shot"),
    "bp_osd": lambda problem, p: BpOsd(problem=problem, p=p),
    "bp_osd_order_0": lambda problem, p: BpOsd(problem=problem, p=p, order=0),
    "qtop_renormalization": _adapter(PYTHON_2, "qtop.py", "QTop"),
    "ttc_greedy": _adapter("node", "ttc.mjs", "ttc-simulator"),
    "spencer_integer_program": _adapter(PYTHON_3, "mip_decoder.py", "QuditLDPCCodes"),
    "qldpc_integer_program": lambda problem, p: QldpcIntegerProgram(problem),
}
DECODERS.update(OTHER_AUTHORS)
