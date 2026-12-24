"""Describe the machine and count events, saying plainly what is unavailable."""

import ctypes
import os
import platform
import struct
import subprocess
import time
from importlib import metadata
from pathlib import Path

_PERF_EVENT_OPEN = {"x86_64": 298, "aarch64": 241}
_HARDWARE, _SOFTWARE = 0, 1
_EVENTS = {
    "cycles": (_HARDWARE, 0),
    "instructions": (_HARDWARE, 1),
    "cache_references": (_HARDWARE, 2),
    "cache_misses": (_HARDWARE, 3),
    "branch_misses": (_HARDWARE, 5),
    "page_faults": (_SOFTWARE, 2),
}


class EventCounters:
    """Count events for the calling thread.

    Events the kernel refuses to open are listed in `unavailable` with the
    reason, and never appear in `counts`.
    """

    def __init__(self):
        libc = ctypes.CDLL(None, use_errno=True)
        number = _PERF_EVENT_OPEN.get(platform.machine())
        self._fds = {}
        self.counts = {}
        self.unavailable = {}
        for name, (kind, config) in _EVENTS.items():
            if number is None:
                self.unavailable[name] = f"no syscall number for {platform.machine()}"
                continue
            attr = bytearray(128)
            struct.pack_into("IIQ", attr, 0, kind, 128, config)
            # Exclude the kernel and hypervisor, which needs no privileges.
            struct.pack_into("Q", attr, 40, 0b1100000)
            raw = (ctypes.c_char * 128).from_buffer(attr)
            fd = libc.syscall(number, raw, 0, -1, -1, 0)
            if fd < 0:
                self.unavailable[name] = os.strerror(ctypes.get_errno())
            else:
                self._fds[name] = fd

    def _read(self):
        return {n: struct.unpack("q", os.read(fd, 8))[0] for n, fd in self._fds.items()}

    def __enter__(self):
        self._start = self._read()
        return self

    def __exit__(self, *_):
        end = self._read()
        self.counts = {name: end[name] - self._start[name] for name in end}
        for fd in self._fds.values():
            os.close(fd)


def status_kib(field):
    """Read a memory field such as VmRSS or VmHWM from /proc/self/status."""
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.startswith(field + ":"):
            return int(line.split()[1])
    raise KeyError(field)


def clock_offset():
    """Wall time minus monotonic time, in seconds. It jumps when a virtual machine is paused."""
    return time.time() - time.monotonic()


def steal_ms():
    """Time the hypervisor ran something else while our CPUs wanted to run."""
    ticks = int(Path("/proc/stat").read_text().splitlines()[0].split()[8])
    return ticks * 1000 / os.sysconf("SC_CLK_TCK")


def cpu_order():
    """Allowed CPUs, one per physical core first, then the SMT siblings."""
    seen, first, siblings = set(), [], []
    for cpu in sorted(os.sched_getaffinity(0)):
        path = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list")
        core = path.read_text().strip() if path.exists() else str(cpu)
        (siblings if core in seen else first).append(cpu)
        seen.add(core)
    return first + siblings, len(first)


def _run(*command):
    try:
        result = subprocess.run(command, capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError):
        return None
    return result.stdout.strip()


def describe():
    lscpu = dict(
        (part.strip() for part in line.split(":", 1))
        for line in (_run("lscpu") or "").splitlines()
        if ":" in line
    )
    versions = {}
    for package in ("numpy", "scipy", "stim", "pymatching", "fusion-blossom", "qutric"):
        try:
            versions[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            versions[package] = None
    memory = Path("/proc/meminfo").read_text().splitlines()[0].split()[1]
    root = Path(__file__).parent
    git = ("git", "-C", str(root))
    _, physical = cpu_order()
    counters = EventCounters()
    with counters:
        pass
    return {
        "cpu": lscpu.get("Model name"),
        "cpu_flags": lscpu.get("Flags", "").split(),
        "caches": {k: v for k, v in lscpu.items() if k.endswith("cache")},
        "logical_cpus": len(os.sched_getaffinity(0)),
        "physical_cores": physical,
        "hypervisor": lscpu.get("Hypervisor vendor"),
        "memory_kib": int(memory),
        "kernel": platform.release(),
        "python": platform.python_version(),
        "rustc": _run("rustc", "--version"),
        "packages": versions,
        "git_commit": _run(*git, "rev-parse", "HEAD"),
        "git_dirty": bool(_run(*git, "status", "--porcelain", ":/", ":!/benchmarks/results")),
        "load_average": os.getloadavg(),
        "counters_available": sorted(counters.counts),
        "counters_unavailable": counters.unavailable,
    }
