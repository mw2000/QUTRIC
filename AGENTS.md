# QUTRIC

Union-find decoding for the toric code: Python for circuits, reference algorithms and
experiments, Rust for the fast decoder. `docs/conventions.md` is the source of truth for
numbering, signs and array layouts. Read it before touching anything that indexes a qubit.

The current goal is to close the accuracy gap with PyMatching on toric codes while staying faster
than PyMatching. Report speed and logical failures together, never one alone.

## Commands

```sh
.agents/setup                 # install the pinned Rust toolchain and the Python environment
uv run pytest                 # Python and end-to-end checks; rebuilds the extension if Rust changed
uv run ruff check . && uv run ruff format --check .
cargo fmt --check && cargo clippy --workspace --all-targets && cargo test --workspace
```

`uv run` builds the extension in release mode, so timings from it are meaningful. Add a
dependency with `uv add` (or `uv add --group dev`) in the commit that first uses it, and commit
`uv.lock` and `Cargo.lock`.

## Rules

- Correctness comes before speed, and speed before convenience.
- Identify edges by ID, never by endpoints: at L = 2 two edges can join the same pair of nodes.
- A correction that leaves a nonzero syndrome is a decoder bug. A correction that leaves a
  logical operator is a logical failure. Count and report them separately.
- Two decoders may return different valid corrections. Compare syndromes and logical outcomes,
  not correction bits.
- Every random function takes an explicit seed or generator. Record the seed with the result.
- Never compare thresholds from different noise models.
- Check inputs at public boundaries and raise a specific error. Assert internal invariants.
- Rust: `qutric-core` and `qutric-decoder` must not depend on Python. No allocation in the
  decoding hot path. `unsafe` is denied; an exception needs a benchmark and a safety comment.
- Performance changes need before and after numbers from the same machine.
- Never publish a number that a committed script did not produce.
- Add no empty modules, and no abstraction without two current users.

## Python style

Python follows [TigerStyle](https://github.com/tigerbeetle/tigerbeetle/blob/main/docs/TIGER_STYLE.md).
Ruff enforces annotations, one condition per assert and `check=`. `tests/test_style.py` enforces
the function length. Review covers the rest.

- Keep functions to 70 lines and lines to 100 columns.
- Bound every loop: use `for _ in range(limit)` and raise when the limit is exceeded. If a deadline
  bounds the loop, say so in a comment.
- Raise `ValueError` or `TypeError` for bad input at public boundaries. Assert internal shapes,
  ranges and invariants, one condition per assert. `reference.py` uses `_require`, which raises
  `InvariantError`.
- Split compound conditions where each case matters.
- Make arguments that could be swapped keyword-only.
- Annotate every function outside tests.
- Put `main` first in scripts.
- Do not abbreviate names, except mathematical ones such as `p`, `r`, `c`, `x` and `z`. Put units
  and qualifiers last, as in `iterations_max`.
- Pass `check=` to `subprocess.run`.
- Write comments that say why.

## README

Keep `README.md` in the shape of [mw2000/buffer](https://github.com/mw2000/buffer)'s: what it is, one
picture, building, testing, license. Put results in `benchmarks/README.md` or
`experiments/README.md`, usage and limits in `docs/usage.md`, and link them.

## Verification

Prefer seeded simulation, differential checks, end-to-end runs and fuzzing to unit tests of
helpers. Each correctness bug gets a regression that replays its seed.

## Git

Commit small changes directly to `main`, rebase before pushing, and never force-push.
