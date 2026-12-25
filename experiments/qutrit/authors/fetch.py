"""Download the other authors' decoders at pinned versions into target/other-authors.

    uv run experiments/qutrit/authors/fetch.py

Nothing is copied into the repository. The downloads are other people's code: `decoders.py` runs
them without network access and without our environment variables. qLDPC comes from PyPI, through
`uv run --with`.
"""

import hashlib
import subprocess
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).parents[3]
FOLDER = ROOT / "target" / "other-authors"
REPOSITORIES = {
    "qudit-single-shot": (
        "https://github.com/MikeVasmer/qudit-single-shot",
        "a25b5d49c8a25c66213ad4ccfeab3837fa4488d3",
    ),
    "QTop": (
        "https://github.com/jacobmarks/QTop",
        "495e1a2e7b982a2993ab6dab2d7864026289462d",
    ),
    "ttc-simulator": (
        "https://github.com/opsforgeconsulting/ttc-simulator",
        "7f283c0fc2decd27d99f1c1fbacea8ae148ab477",
    ),
    "qutrit-depth5-qldpc": (
        "https://github.com/Andyi955/qutrit-depth5-qldpc",
        "a9468a4f32bd42182d2f3fcb1b8f75ffc3ac44e2",
    ),
    "QuditLDPCCodes": (
        "https://github.com/txhaug/QuditLDPCCodes",
        "a1e8073383fda908d7c7ab1c89181fd00d0a936b",
    ),
}
PYTHON_PACKAGES = [
    "anytree==2.13.0",
    "mip==2.0.2",
    "networkx==3.7",
    "numpy==2.5.5",
    "scipy==1.18.1",
]
# QTop needs Python 2 and networkx 1. No installer but conda still offers both.
MICROMAMBA = "https://github.com/mamba-org/micromamba-releases/releases/download/2.3.2-0/micromamba-linux-64.tar.bz2"
MICROMAMBA_SHA256 = "5512233cdd8564a671626081026dc861537a963baa06706baab08fac6f3bb9d2"
PYTHON_2_PACKAGES = ["python=2.7.15", "networkx=1.11", "numpy=1.16.5", "matplotlib-base=2.2.5"]


def main() -> None:
    FOLDER.mkdir(parents=True, exist_ok=True)
    for name, (url, commit) in REPOSITORIES.items():
        checkout = FOLDER / name
        if not checkout.exists():
            run("git", "init", "--quiet", checkout)
        run("git", "-C", checkout, "fetch", "--quiet", "--depth=1", url, commit)
        run("git", "-C", checkout, "checkout", "--quiet", "--detach", "FETCH_HEAD")
    build_rust()
    if not (FOLDER / "python3").exists():
        run("uv", "venv", "--quiet", "--python=3.12", FOLDER / "python3")
        python = FOLDER / "python3/bin/python"
        run("uv", "pip", "install", "--quiet", "--python", python, *PYTHON_PACKAGES)
    if not (FOLDER / "python2").exists():
        install_python_2()


def build_rust() -> None:
    # Cargo refuses a package inside our workspace, so compile its only file with the options of its
    # release profile. Our folder's rust-toolchain.toml picks the compiler of our own decoder.
    source = FOLDER / "qutrit-depth5-qldpc/rust/src/main.rs"
    options = ["--edition=2021", "-Copt-level=3", "-Clto", "-Ccodegen-units=1", "--cap-lints=allow"]
    run("rustc", *options, "-o", FOLDER / "qutrit-decode", source)


def install_python_2() -> None:
    archive = FOLDER / "micromamba.tar.bz2"
    urllib.request.urlretrieve(MICROMAMBA, archive)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    if digest != MICROMAMBA_SHA256:
        raise ValueError(f"{MICROMAMBA} has the unexpected digest {digest}")
    with tarfile.open(archive) as files:
        files.extract("bin/micromamba", FOLDER, filter="data")
    options = ["--yes", "--quiet", "--override-channels", "--channel=conda-forge"]
    places = ["--root-prefix", FOLDER / "micromamba", "--prefix", FOLDER / "python2"]
    run(FOLDER / "bin/micromamba", "create", *options, *places, *PYTHON_2_PACKAGES)


def run(*command: str | Path) -> None:
    subprocess.run(command, cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
