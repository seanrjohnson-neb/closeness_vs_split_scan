#!/usr/bin/env python3
"""Record the hardware and software a benchmark run used, to <out>/system.json.

Hardware comes from the kernel (/proc), so inside a container it describes the host.
Inside a container, "os" is the image's OS, not the host's. Tool versions come from
/opt/hornung_benchmark/versions.json, written when the container image was built (pinned commits of domainator and domainatoredux, rustc, target CPU),
plus the Python packages actually imported.
"""

from __future__ import annotations

import datetime
import json
import os
import platform
import re
import sys
from importlib import metadata
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT  # noqa: E402

VERSIONS = Path(os.environ.get("HB_VERSIONS", "/opt/hornung_benchmark/versions.json"))
PACKAGES = ["domainator", "numpy", "scipy", "pandas", "networkx", "numba", "llvmlite", "h5py",
            "matplotlib", "PyYAML"]


def read(path: str) -> str:
    try:
        return Path(path).read_text()
    except OSError:
        return ""


def main() -> int:
    cpuinfo = read("/proc/cpuinfo")
    model = re.search(r"model name\s*:\s*(.*)", cpuinfo)
    flags = re.search(r"^flags\s*:\s*(.*)$", cpuinfo, re.M)
    flags = set(flags.group(1).split()) if flags else set()
    physical = {(m.group(1), m.group(2)) for m in
                re.finditer(r"physical id\s*:\s*(\d+).*?core id\s*:\s*(\d+)", cpuinfo, re.S)}
    mem_kb = re.search(r"MemTotal:\s+(\d+)", read("/proc/meminfo"))
    osrel = dict(re.findall(r'^(\w+)="?([^"\n]*)"?$', read("/etc/os-release"), re.M))
    info = {
        "recorded": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "hardware": {
            "cpu": model.group(1).strip() if model else platform.processor(),
            "physical_cores": len(physical) or None,
            "logical_cpus": os.cpu_count(),
            "avx2": "avx2" in flags,
            "avx512f": "avx512f" in flags,
            "mem_gb": round(int(mem_kb.group(1)) / 2**20, 1) if mem_kb else None,
        },
        "kernel": platform.release(),
        "wsl": "microsoft" in platform.release().lower(),
        "in_container": bool(os.environ.get("APPTAINER_CONTAINER") or os.environ.get("SINGULARITY_CONTAINER")),
        "os": osrel.get("PRETTY_NAME"),
        "build": json.loads(VERSIONS.read_text()) if VERSIONS.exists() else None,
        "python": platform.python_version(),
        "packages": {},
    }
    for pkg in PACKAGES:
        try:
            info["packages"][pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            info["packages"][pkg] = None
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "system.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
