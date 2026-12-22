"""Utilidades compartidas: metadatos, escritura de resultados y paralelismo."""
import json
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def meta(**cfg):
    import numpy, ortools, scipy
    try:
        rev = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "status", "--porcelain", "src", "experiments"], cwd=ROOT,
                                    capture_output=True, text=True).stdout.strip())
    except OSError:
        rev, dirty = None, None
    return {"config": cfg, "commit": rev, "arbol_modificado": dirty, "python": platform.python_version(),
            "numpy": numpy.__version__, "scipy": scipy.__version__, "ortools": ortools.__version__}


def save(name, header, rows, t0):
    header["segundos"] = round(time.time() - t0, 1)
    p = ROOT / "results" / f"{name}.json"
    p.write_text(json.dumps({"meta": header, "filas": rows}, indent=1, default=float))
    print(f"{p.relative_to(ROOT)}: {sum(map(len, rows.values())) if isinstance(rows, dict) else len(rows)} filas en {header['segundos']} s")


def pmap(f, jobs, workers=4):
    with ProcessPoolExecutor(workers) as ex:
        return list(ex.map(f, jobs))
