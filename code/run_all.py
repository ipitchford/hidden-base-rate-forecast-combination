"""Replay every computational check in the paper and compare with the recorded output.

Usage (from this folder, Python 3.12 with the packages in requirements.txt):
    python3 -B run_all.py            # verify SHA256SUMS, run all checks, compare with logs/
    python3 -B run_all.py --quick    # skip the four slowest scripts
    python3 -B run_all.py --figures  # also redraw the figures (rewrites ../figures/*.pdf)
    python3 -B run_all.py --record   # rewrite logs/ from a fresh run (maintainers only)

Each script is run in its own folder with a fresh interpreter, single-threaded.
Output lines that report running time are excluded from the comparison.
The human-data scripts in empirical/human need a public data file that is not
redistributed here; see empirical/human/README.md.  They are not run by this script.
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in the checks carry the proofs.")
import hashlib
import os
import re
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LOGS = HERE / "logs"

CHECKS = [  # (folder relative to code/, script, slow)
    ("certificates/two_experts", "verify_two.py", False),
    ("certificates/two_experts", "product.py", False),
    ("certificates/two_experts", "verify_affine.py", False),
    ("certificates/average_prior", "verify_average.py", False),
    ("certificates/average_prior", "verify_iid.py", True),
    ("certificates/average_prior", "verify_independent.py", True),
    ("certificates/average_prior", "verify_general_average.py", True),
    ("certificates/average_prior/second", "check.py", False),
    ("certificates/average_prior/second", "tests.py", False),
    ("certificates/panels", "verify_finite.py", False),
    ("certificates/panels", "verify_mean.py", False),
    ("certificates/panels", "separation_check.py", False),
    ("certificates/panels", "series_checks.py", False),
    ("certificates/panels", "affinity_checks.py", False),
    ("numerics", "diagnostics.py", False),
    ("numerics", "gaussian_bounds.py", False),
    ("numerics", "three_experts.py", False),
    ("numerics", "claim_values.py", False),
    ("numerics", "attack_two.py", True),
    ("empirical/bench", "benchmark.py", False),
    (".", "rules.py", False),
    (".", "panel_rules.py", False),
]
TIMING = re.compile(r"(\btook\b|\belapsed\b|\bseconds?\b|\bruntime\b)", re.I)


def clean(text):
    return "\n".join(l.rstrip() for l in text.splitlines() if not TIMING.search(l)).strip() + "\n"


def verify_sums():
    sums = ROOT / "SHA256SUMS"
    if not sums.exists():
        raise SystemExit("SHA256SUMS not found next to code/; cannot verify file integrity.")
    bad = []
    for line in sums.read_text().splitlines():
        if not line.strip():
            continue
        digest, name = line.split(None, 1)
        name = name.lstrip("*")
        if name in ("SHA256SUMS",):
            continue
        p = ROOT / name
        if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            bad.append(name)
    if bad:
        raise SystemExit("SHA256 mismatch or missing file: " + ", ".join(bad))
    print("SHA256SUMS: all listed files match")


def main(argv):
    record = "--record" in argv
    quick = "--quick" in argv
    if not record:
        verify_sums()
    env = dict(os.environ)
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[k] = "1"
    checks = list(CHECKS)
    if "--figures" in argv:
        checks.append(("numerics", "figures.py", False))
    LOGS.mkdir(exist_ok=True)
    failures = []
    for folder, script, slow in checks:
        if quick and slow:
            print(f"skip   {folder}/{script} (--quick)")
            continue
        t0 = time.time()
        proc = subprocess.run([_sys.executable, "-B", script], cwd=HERE / folder, env=env,
                              capture_output=True, text=True)
        dt = time.time() - t0
        out = clean(proc.stdout)
        log = LOGS / (folder.replace("/", "__").replace(".", "root") + "__" + script.replace(".py", ".txt"))
        if proc.returncode != 0:
            failures.append(script)
            print(f"FAIL   {folder}/{script} exit {proc.returncode} ({dt:.0f} s)\n{proc.stderr[-2000:]}")
            continue
        if record:
            log.write_text(out)
            print(f"record {folder}/{script} ({dt:.0f} s)")
        elif not log.exists() or log.read_text() != out:
            failures.append(script)
            print(f"DIFF   {folder}/{script}: output differs from {log.name} ({dt:.0f} s)")
        else:
            print(f"pass   {folder}/{script} ({dt:.0f} s)")
    if failures:
        raise SystemExit("Failed: " + ", ".join(failures))
    print("All checks passed." if not record else "Logs recorded.")


if __name__ == "__main__":
    main(_sys.argv[1:])
