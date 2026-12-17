"""Recompute the tables from the packed inputs. No network or extractions needed."""

import os, subprocess, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor


def execute(task):
    here = Path(__file__).resolve().parent
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    print("Computing", task, flush=True)
    subprocess.run(
        [sys.executable, str(here / (task + ".py"))], cwd=here, env=env, check=True
    )


if __name__ == "__main__":
    execute("audit")
    with ThreadPoolExecutor(3) as pool:

        def group(names):
            list(pool.map(execute, names.split()))

        group("shear history independent")
        group("challenge area panels phot recent")

    execute("build")
