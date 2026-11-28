"""Verify every Python lockfile version in the active interpreter.

Also stops if an optional pandas accelerator is installed: Bottleneck and
numexpr replace pandas' own median, rank and arithmetic routines and change
results in the last floating-point digits (amplified by the GLDS resampling).
"""
from pathlib import Path
import hashlib
import importlib.metadata as metadata
import json
import platform
import re
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    lock = ROOT / "environment/requirements.lock"
    expected = re.findall(r"^([A-Za-z0-9_.-]+)==([^\s\\]+)", lock.read_text(), re.M)
    rows = []
    for name, version in expected:
        installed = metadata.version(name)
        assert installed == version, (name, version, installed)
        rows.append(dict(package=name, expected=version, installed=installed))
    extras = []
    for name in ("bottleneck", "numexpr"):
        try:
            extras.append(f"{name} {metadata.version(name)}")
        except metadata.PackageNotFoundError:
            pass
    if extras:
        raise SystemExit("Packages outside the lockfile that change pandas results are "
                         "installed: " + ", ".join(extras) + ". Use a clean environment.")
    assert metadata.version("numpy") == "2.4.6"
    assert metadata.version("decoupler") == "2.2.0"
    result = dict(python=sys.version, platform=platform.platform(),
                  lockfile_sha256=hashlib.sha256(lock.read_bytes()).hexdigest(),
                  packages=rows, all_versions_match=True)
    (ROOT / "work").mkdir(exist_ok=True)
    (ROOT / "work/python_environment_validation.json").write_text(json.dumps(result, indent=2))
    print(f"All {len(rows)} hashed-lockfile Python versions verified.")


if __name__ == "__main__":
    main()
