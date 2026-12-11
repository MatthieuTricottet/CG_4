"""``python -m cg4``: run the CG4 producers and refresh paper/values/index.tex.

Each script runs from the CG4 root with the environment of the CG3 pipeline
(``cg3.runner.build_environment``: deterministic hashing, src/ on PYTHONPATH).
Its stdout and stderr go to output/logs/; on success the stdout is archived as
``<script>.txt`` and the value fragment must have been rewritten.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import time

from cg3.latex_values import find_duplicate_keys, read_fragments, write_index
from cg3.runner import build_environment

from cg4 import paths
from cg4.producers import PRODUCERS, Producer, by_name


def run(producer: Producer, timeout: float) -> tuple[bool, str]:
    """Run *producer*; return (success, message)."""
    missing = [p for p in producer.inputs if not p.exists()]
    if missing:
        return False, "missing inputs: " + ", ".join(str(p) for p in missing)
    paths.LOG_DIR.mkdir(parents=True, exist_ok=True)
    out_log = paths.LOG_DIR / f"{producer.name}.stdout.txt"
    err_log = paths.LOG_DIR / f"{producer.name}.stderr.txt"
    env = build_environment()
    env["PYTHONPATH"] = str(paths.SOURCE_DIR) + os.pathsep + env["PYTHONPATH"]
    started_wall, started = time.time(), time.perf_counter()
    try:
        with out_log.open("w", encoding="utf-8") as out, err_log.open("w", encoding="utf-8") as err:
            done = subprocess.run([sys.executable, str(producer.script)], cwd=paths.PROJECT_ROOT, env=env,
                                  stdout=out, stderr=err, timeout=timeout, check=False)
    except subprocess.TimeoutExpired:
        return False, f"no result after {timeout:.0f} s"
    duration = time.perf_counter() - started
    if done.returncode != 0:
        tail = err_log.read_text(encoding="utf-8", errors="replace").splitlines()[-5:]
        return False, "\n".join(tail) or f"exit status {done.returncode}"
    fragment = producer.values_path
    if not fragment.exists() or fragment.stat().st_mtime < started_wall:
        return False, f"exited cleanly but did not write {fragment.name}"
    shutil.copyfile(out_log, producer.output)
    return True, f"{duration:.1f} s"


def refresh_index() -> None:
    """Rewrite index.tex for the producers whose fragment exists; fail on duplicate keys."""
    fragments = read_fragments(paths.VALUES_DIR)
    duplicates = find_duplicate_keys(fragments)
    if duplicates:
        raise SystemExit("duplicate value keys: " + "; ".join(f"{k} in {', '.join(v)}" for k, v in duplicates.items()))
    orphans = sorted(set(fragments) - {p.name for p in PRODUCERS})
    if orphans:
        raise SystemExit("fragments without a producer: " + ", ".join(orphans))
    write_index([p.name for p in PRODUCERS if p.values_path.exists()], paths.VALUES_DIR)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m cg4", description=__doc__.splitlines()[0])
    parser.add_argument("--only", nargs="+", metavar="NAME", help="run only these producers")
    parser.add_argument("--list", action="store_true", help="list the producers and exit")
    parser.add_argument("--index-only", action="store_true", help="only rewrite paper/values/index.tex")
    parser.add_argument("--timeout", type=float, default=1800.0, help="per-producer timeout in seconds")
    args = parser.parse_args(argv)

    if args.list:
        for p in PRODUCERS:
            print(f"{p.name:38s} {p.author:7s} {p.description}")
        return 0
    print(f"CG4 root: {paths.PROJECT_ROOT}\nCG3 data and library: {paths.CG3_ROOT}")
    failures = 0
    if not args.index_only:
        for producer in by_name(args.only) if args.only else PRODUCERS:
            ok, message = run(producer, args.timeout)
            failures += not ok
            print(f"[{'ok' if ok else 'FAILED'}] {producer.name}: {message}")
    refresh_index()
    print(f"index: {paths.VALUES_INDEX.relative_to(paths.PROJECT_ROOT)}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
