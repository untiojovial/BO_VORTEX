"""Análisis fijado en docs/04_protocolo_confirmacion.md. No genera datos."""
import json
import sys
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[1] / "results"
load = lambda n: json.loads((R / f"{n}.json").read_text())["filas"]
suf = sys.argv[1] if len(sys.argv) > 1 else "confirmacion"
Q = [0.00625, 0.99375]


def boot(stat, n, B=10_000):
    i = np.random.default_rng(12345).integers(0, n, (B, n))
    return np.quantile(np.array([stat(k) for k in i]), Q)


def line(name, est, ci, ok):
    print(f"{name}: {est:+.4f}  IC98,75 [{ci[0]:+.4f}, {ci[1]:+.4f}]  -> {'CONFIRMADA' if ok else 'NO CONFIRMADA'}")


e1 = load(f"e1_{suf}")
risk = {k: np.array([r["P"] - r["valor"][k] for r in e1]) for k in e1[0]["valor"]}
b = risk["kg_biblioteca"]
rel = lambda k: (lambda i: (risk[k][i] - b[i]).mean() / b[i].mean())
al = np.arange(len(e1))
print(f"E1 n={len(e1)}; |KG puntual| máx {max(r['max_abs_kg_puntual'] for r in e1):.1e}")
ci = boot(rel("transporte_K"), len(e1)); line("H1 transporte_K vs biblioteca (<0,02)", rel("transporte_K")(al), ci, ci[1] < 0.02)
ci = boot(rel("info_campo"), len(e1)); line("H2 info_campo vs biblioteca (>0)", rel("info_campo")(al), ci, ci[0] > 0)
a = load(f"e2a_{suf}")
x = np.array([r["valor"]["kg_puntual"] / r["mejor"] for r in a])
ci = boot(lambda i: x[i].mean(), len(x)); line(f"H3 fracción KG puntual (>0,95), n={len(x)}", x.mean(), ci, ci[0] > 0.95)
c = load(f"e2b_{suf}")
S = sorted({r["seed"] for r in c})
d = np.array([np.mean([r["valor"]["kg_biblioteca"] - r["valor"]["kg_puntual"] for r in c if r["seed"] == s]) for s in S])
ci = boot(lambda i: d[i].mean(), len(d)); line(f"H4 biblioteca - KG puntual (>0), n={len(d)}", d.mean(), ci, ci[0] > 0)
med = lambda rows, k: float(np.median([r["segundos"][k] for r in rows]))
print("Ventaja de cálculo:", {n: (round(med(rw, "transporte_K"), 2), round(med(rw, "kg_biblioteca"), 2)) for n, rw in (("E1", e1), ("E2-A", a))},
      "->", all(med(rw, "transporte_K") < med(rw, "kg_biblioteca") for rw in (e1, a)))
e3 = load(f"e3_{suf}")
r2 = {s: float(np.median([h["r2"] for h in e3["armonico"] if h["soft"] == s])) for s in (0.1, 0.3, 1.0)}
print("E3 R2 mediano:", r2, "-> afirmación aplicada", "RETIRADA" if min(r2.values()) < 0.9 else "se mantiene")
m = {k: float(np.mean([h[k] for h in e3["control"]])) for k in ("sin_memoria", "con_memoria", "dos_ramas")}
print("E3 pérdida relativa:", {k: round(v, 5) for k, v in m.items()}, "-> advertencia sobre memoria obligatoria:", m["con_memoria"] < 0.5 * m["sin_memoria"])
