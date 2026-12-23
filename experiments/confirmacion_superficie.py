"""Análisis fijado en docs/09_protocolo_superficie.md. No genera datos.

Uso: confirmacion_superficie.py [archivo de results sin extensión]
"""
import json
import sys
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parents[1] / "results"
name = sys.argv[1] if len(sys.argv) > 1 else "e6_confirmacion"
rows = json.loads((R / f"{name}.json").read_text())["filas"]
Q = [0.00625, 0.99375]
LEY = [(0.23272, 0.07093), (0.13459, 0.03435)]                  # (pendiente, ordenada) del piloto: paso grande y paso pequeño
seeds = sorted({r["seed"] for r in rows})
bins = sorted({r["bin"] for r in rows}, reverse=True)
idx = np.random.default_rng(12345).integers(0, len(seeds), (10_000, len(seeds)))


def diff(a, b, f=lambda r: True):
    return np.array([np.mean([100 * (r["eta"][a] - r["eta"][b]) for r in rows if r["seed"] == s and f(r)]) for s in seeds])


def line(txt, d, ok=None):
    c = np.quantile(d[idx].mean(1), Q)
    print(f"{txt}: n={len(d)} {d.mean():+.3f} puntos  IC98,75 [{c[0]:+.3f}, {c[1]:+.3f}]" + (f"  -> {'CONFIRMADA' if ok(c) else 'NO CONFIRMADA'}" if ok else ""))
    return c


pos = lambda c: c[0] > 0
c9 = line("H9 cortes de transporte w_K - envolvente LSPV+h (>0)", diff("flujo_K", "lspv32_envolvente"), pos)
line("H10 con ascenso final: desde cortes - desde mínimos cuadrados ponderados (>0)", diff("flujo_amplitud+ascenso", "mc_ponderado+ascenso"), pos)
c11 = line("H11 peso w_K del Teorema A - peso de irradiancia (>0)", diff("flujo_K", "flujo_irradiancia"), pos)

T = np.array([[[r["T"] for r in rows if r["seed"] == s and r["bin"] == k and r["snr"] is None] for s in seeds] for k in bins])
L = np.array([[[1 - np.sqrt(r["eta"]["cota_verdad"]) for r in rows if r["seed"] == s and r["bin"] == k and r["snr"] is None] for s in seeds] for k in bins])
E = L - np.array([a * t + b for (a, b), t in zip(LEY, T)])


def r2(i):
    e, l = E[:, i].reshape(len(bins), -1), L[:, i].reshape(len(bins), -1)
    return 1 - (e**2).mean(1) / l.var(1)


b = np.array([r2(i).min() for i in idx])
c = np.quantile(b, Q)
print(f"H12 pérdida de amplitud = a T + b con coeficientes del piloto, R2 {r2(np.arange(len(seeds))).round(3).tolist()}; mínimo IC98,75 [{c[0]:.3f}, {c[1]:.3f}]  -> {'CONFIRMADA' if c[0] > 0.8 else 'NO CONFIRMADA'} (>0,8)")
print("Relevancia práctica: H9 >= 1 punto:", "SÍ" if c9[0] >= 1 else "NO", "| H11 >= 0,5 puntos:", "SÍ" if c11[0] >= 0.5 else "NO", "| H11 descartada (<0,5):", bool(c11[1] < 0.5))

print("\nSecundarias, sin contraste")
for ry in sorted({r["rytov"] for r in rows}):
    f = lambda r: r["rytov"] == ry
    for a, b_ in (("flujo_K", "lspv32_envolvente"), ("flujo_amplitud+ascenso", "mc_ponderado+ascenso"), ("flujo_K", "flujo_irradiancia")):
        line(f"   Rytov {ry}: {a} - {b_}", diff(a, b_, f))
for a, b_ in (("lspv7", "mc_ponderado"), ("lspv7_ajuste_ponderado", "lspv7"), ("lspv32_envolvente", "lspv7_ajuste_ponderado"), ("mc_ponderado+ascenso", "flujo_K"), ("mc_ponderado+ascenso", "lspv32_envolvente"),
              ("flujo_amplitud+ascenso", "lspv32_envolvente+ascenso"), ("optimo_local", "flujo_amplitud+ascenso"), ("optimo_local", "flujo_K"), ("flujo_K", "lspv7")):
    line(f"   {a} - {b_}", diff(a, b_))
for j, k in enumerate(bins):
    t, l = T[j].ravel(), L[j].ravel()
    p = [r["pasos_r0"] for r in rows if r["bin"] == k][0]
    a, b0 = np.polyfit(t, l, 1)
    print(f"   paso/r0={p:.2f}: pendiente reajustada {a:.4f}, ordenada {b0:.4f}, sesgo de la ley congelada {E[j].mean():+.4f}, RMSE {np.sqrt((E[j]**2).mean()):.4f}, pérdida media {l.mean():.3f}")
