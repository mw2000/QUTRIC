# QUTRIC

Union-find decoding for the **qutrit** toric code: Python for lattices, sampling, reference
algorithms and experiments, Rust for the fast decoder.

The current goal is a fast, accurate union-find decoder for qutrit toric codes, compared with
existing qutrit decoders. Report speed and logical failures together, never one alone.

The repository holds two versions. Name the version whenever you report a result.

| Version | Code | Source of truth | State |
| --- | --- | --- | --- |
| Qutrit | `python/qutric/qutrit/` | `docs/qutrit-conventions.md` | Reference and Rust decoders done, comparison in progress |
| Qubit | `python/qutric/*.py` | `docs/conventions.md` | Finished. Keep it working |

Read the conventions of the version you work on before touching anything that indexes an edge.

## Commands

```sh
.agents/setup                 # install the pinned Rust toolchain and the Python environment
uv run pytest                 # Python and end-to-end checks; rebuilds the extension if Rust changed
uv run ruff check . && uv run ruff format --check .
cargo fmt --check && cargo test --workspace
cargo clippy --workspace --all-targets --all-features -- -D warnings
```

`uv run` builds the extension in release mode, so timings from it are meaningful. Add a
dependency with `uv add` (or `uv add --group dev`) in the commit that first uses it, and commit
`uv.lock` and `Cargo.lock`.

`benchmarks/native` and `benchmarks/baselines` are their own Cargo workspaces, so the commands above
skip them. CI lints and formats them too; add `--manifest-path benchmarks/native/Cargo.toml`, or the
same for `baselines`, to check them.

## Rules

- Correctness comes before speed, and speed before convenience.
- Identify edges by ID, never by endpoints: at L = 2 two edges can join the same pair of nodes.
- Qutrit edges have a direction: `[tail, head]`, and power k adds k to the tail's charge and -k to
  the head's. Swapping the ends is a sign error. Store -1 as 2, and widen uint8 before long sums.
- A correction that leaves a nonzero syndrome is a decoder bug. A correction that leaves a
  logical operator is a logical failure. Count and report them separately.
- Two decoders may return different valid corrections. Compare syndromes and logical outcomes,
  not correction bits.
- Every random function takes an explicit seed or generator. Record the seed with the result.
- Never compare thresholds from different noise models, or qubit numbers with qutrit numbers.
- Qutrit rates are the total chance of any error. Convert a paper's rate before comparing.
- Stim only samples qubits and PyMatching only decodes them. Sample qutrits with `sample_memory`.
- Check inputs at public boundaries and raise a specific error. Assert internal invariants.
- Rust: `qutric-core` and `qutric-decoder` must not depend on Python. No allocation in the
  decoding hot path. `unsafe` is denied; an exception needs a benchmark and a safety comment.
- Performance changes need before and after numbers from the same machine.
- Never publish a number that a committed script did not produce.
- Never call QUTRIC the first union-find decoder for qutrits. `docs/qutrit-research.md` lists earlier
  ones and says what we can claim.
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

## Rust style

Follow TigerStyle, and [mw2000/buffer](https://github.com/mw2000/buffer) where the two disagree:
`usize` for counts and limits, small dependencies such as `thiserror`, and compound conditions are
fine. CI turns every lint warning into an error.

- Keep functions to 70 lines and lines to 100 columns. Do not abbreviate names.
- Give each crate a short README, included as its crate doc. `lib.rs` only declares private modules
  and re-exports their public items.
- Put every size limit in `qutric-core/src/limits.rs`, with a `_MAX` or `_MIN` suffix, and check
  relations between limits at compile time.
- Bound every growth loop and assert the bound. Use `assert!`, which stays on in release builds. Put
  a check behind `cfg!(debug_assertions)` only if it slows the hot path, and say so.
- Return `thiserror` errors for bad input at public boundaries, with an `# Errors` section.
- Use `expect` with the reason, not `unwrap`. Give every lint exception a reason.
- Declare dependencies in `[workspace.dependencies]`.

## README

Keep `README.md` in the shape of [mw2000/buffer](https://github.com/mw2000/buffer)'s: what it is, one
picture, building, testing, license. Put results in `benchmarks/README.md` or
`experiments/README.md`, usage and limits in `docs/usage.md`, and link them.

## Verification

Prefer seeded simulation, differential checks, end-to-end runs and fuzzing to unit tests of
helpers. Each correctness bug gets a regression that replays its seed.

## Git

Commit small changes directly to `main`, rebase before pushing, and never force-push.
