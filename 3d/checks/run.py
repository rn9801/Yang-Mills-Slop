"""Run the diagnostics sequentially in distinct Python processes."""
import os
from pathlib import Path
import subprocess
import sys

def main():
    here = Path(__file__).resolve().parent
    checks = sorted(here.glob('check_*.py'))
    if not checks:
        raise SystemExit("No diagnostics found")
    env = os.environ.copy()
    env.pop("PYTHONOPTIMIZE", None)
    env.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    failures = []
    for path in checks:
        print(f"\n== {path.name} ==", flush=True)
        status = subprocess.run([sys.executable, "-B", str(path)], cwd=here, env=env)
        if status.returncode:
            failures.append(path.name)
    if failures:
        raise SystemExit("Failed checks — " + ", ".join(failures))
    print(f"\nAll {len(checks)} finite-dimensional diagnostics passed.")

if __name__ == "__main__":
    main()
