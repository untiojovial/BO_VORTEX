"""Análisis fijado en docs/07_protocolo_optica.md. No genera datos.

Uso: confirmacion_optica.py [piloto|confirmacion]
"""
import json
import sys
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[1] / "results"
suf = sys.argv[1] if len(sys.argv) > 1 else "confirmacion"
load = lambda n: json.loads((R / f"{n}_{suf}.json").read_text())["filas"]
Q = [0.00625, 0.99375]


def by_seed(rows, f):
    return np.array([np.mean([f(r) for r in rows if r["seed"] == s]) for s in sorted({r["seed"] for r in rows})])


def ci(d, B=10_000):
    i = np.random.default_rng(12345).integers(0, len(d), (B, len(d)))
    return np.quantile(d[i].mean(1), Q)


def line(name, d, ok, unit=""):
    c = ci(d)
    print(f"{name}: n={len(d)} {d.mean():+.4f}{unit}  IC98,75 [{c[0]:+.4f}, {c[1]:+.4f}]" + (f"  -> {'CONFIRMADA' if ok(c) else 'NO CONFIRMADA'}" if ok else ""))
    return c


mean = lambda r, k, hw: float(np.mean(np.array(r["valor"][k])[:, hw]))
O = load("e5o")
for hw, nh in ((0, "lámina"), (1, "espejo")):
    f = lambda a, b: by_seed(O, lambda r: (mean(r, a, hw) - mean(r, b, hw)) / r["oraculo"][hw])
    if hw == 0:
        line("H5 fase desconocida, biblioteca - KG puntual, |.|<0,02 del oráculo", f("kg_biblioteca", "kg_puntual"), lambda c: -0.02 < c[0] and c[1] < 0.02)
    else:
        line(f"   secundaria, {nh}: biblioteca - KG puntual", f("kg_biblioteca", "kg_puntual"), None)
    line(f"   secundaria, {nh}: KG puntual - rejilla", f("kg_puntual", "rejilla"), None)
T = [r for r in load("e5t") if r["tau"] == 0.2]
g = lambda r: (r["valor"]["kg_biblioteca"] - r["valor"]["kg_puntual"]) / (r["mejor"] - r["V0"])
line("H6 fase a 10 grados, K=4 y 8, un paso, biblioteca - KG puntual (>0)", by_seed(T, g), lambda c: c[0] > 0)
line("   secundaria: la misma diferencia en puntos de rendimiento", by_seed(T, lambda r: 100 * (r["valor"]["kg_biblioteca"] - r["valor"]["kg_puntual"]) / r["P"]), None)
C = [r for r in load("e5c") if r["grados"] == 10]
h = lambda a, b, hw=(0, 1): by_seed(C, lambda r: 100 * np.mean([mean(r, a, x) - mean(r, b, x) for x in hw]))
c7 = line("H7 óptica calibrada a 10 grados, biblioteca - KG puntual (>0)", h("kg_biblioteca", "kg_puntual"), lambda c: c[0] > 0, " puntos")
line("H8 óptica calibrada a 10 grados, biblioteca - rejilla doble (>0)", h("kg_biblioteca", "rejilla_doble"), lambda c: c[0] > 0, " puntos")
for a, b in (("kg_puntual", "rejilla_doble"), ("kg_puntual", "max_varianza"), ("kg_biblioteca", "max_varianza")):
    line(f"   secundaria: {a} - {b}", h(a, b), None, " puntos")
for hw, nh in ((0, "lámina"), (1, "espejo")):
    line(f"   secundaria, {nh}: biblioteca - KG puntual", h("kg_biblioteca", "kg_puntual", (hw,)), None, " puntos")
rec = float(np.mean([np.mean(np.subtract(r["oraculo"], r["previa"])) for r in C]) * 100)
print(f"   recuperable (oráculo - previa): {rec:.2f} puntos")
est = h("kg_biblioteca", "kg_puntual").mean()
print("Relevancia práctica de la adquisición acoplada (>= 1 punto):", "SÍ" if c7[0] > 0 and est >= 1 else "NO",
      "| descartada (extremo superior < 1 punto):", bool(c7[1] < 1))
