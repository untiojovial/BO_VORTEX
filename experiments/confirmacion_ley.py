"""Análisis fijado en docs/11_protocolo_ley.md. No genera datos.

Uso: confirmacion_ley.py [archivo de results sin extensión]
"""
import sys

import numpy as np

from ajuste_ley import FORMAS, design, load, within

LEYES = {"T": ("saturada", (1.21497, 0.07789)), "raiz_N": ("lineal", (0.10019, 0.02441)), "T1": ("lineal", (0.52761, 0.06982))}
Q = [1 / 120, 1 - 1 / 120]                                       # 98,33 %: tres contrastes


def report(rows, contrast):
    y = np.array([r["perdida"] for r in rows])
    seeds = np.array([r["seed"] for r in rows])
    S = np.unique(seeds)
    p = {d: FORMAS[f][1](design(rows, d) @ np.array(c)) for d, (f, c) in LEYES.items()}
    mse = {d: np.array([np.mean((y - p[d])[seeds == s] ** 2) for s in S]) for d in p}
    i = np.random.default_rng(12345).integers(0, len(S), (10_000, len(S)))
    rmse = {d: np.sqrt(m[i].mean(1)) for d, m in mse.items()}
    ci = lambda b: "[{:+.4f}, {:+.4f}]".format(*np.quantile(b, Q))
    v = lambda ok: ("  -> " + ("CONFIRMADA" if ok else "NO CONFIRMADA")) if contrast else ""
    e = {d: np.sqrt(m.mean()) for d, m in mse.items()}
    print(f"n = {len(S)} semillas, {len(rows)} superficies, pérdida media {y.mean():.3f}, desviación {y.std():.3f}")
    print(f"H13 RMSE de la ley con T: {e['T']:.4f} {ci(rmse['T'])}" + v(np.quantile(rmse["T"], Q[1]) < 0.02) + " (< 0,02)")
    for h, d, t in (("H14", "raiz_N", "contar vórtices"), ("H15", "T1", "longitud de corte sin peso")):
        b = rmse[d] - rmse["T"]
        print(f"{h} RMSE de {t} ({e[d]:.4f}) - RMSE con T: {e[d] - e['T']:+.4f} {ci(b)}" + v(np.quantile(b, Q[0]) > 0) + " (> 0)")
    print("   R2 dentro de celda:", {d: round(within(rows, y, q), 2) for d, q in p.items()}, "| R2 global:", {d: round(1 - np.mean((y - q) ** 2) / y.var(), 3) for d, q in p.items()})
    for D in sorted({r["D_r0"] for r in rows}):
        for k in sorted({r["bin"] for r in rows}):
            j = np.array([r["D_r0"] == D and r["bin"] == k for r in rows])
            if j.any():
                print(f"   D/r0={D:g} paso/r0={rows[int(np.argmax(j))]['paso_r0']:.2f}: pérdida {y[j].mean():.3f} | sesgo y RMSE:", {d: (round(float((y - q)[j].mean()), 4), round(float(np.sqrt(np.mean((y - q)[j] ** 2))), 4)) for d, q in p.items()})


if __name__ == "__main__":
    rows = load(sys.argv[1] if len(sys.argv) > 1 else "e7_confirmacion")
    dentro = [r for r in rows if r["paso_r0"] <= 1.5]
    print("Configuraciones del contraste (paso/r0 <= 1,5)")
    report(dentro, True)
    if len(dentro) < len(rows):
        print("\nFuera del dominio declarado (paso/r0 > 1,5), sin contraste")
        report([r for r in rows if r["paso_r0"] > 1.5], False)
