"""Ajusta las leyes candidatas de E7 con los datos ya vistos de E6 (exploratorio)."""
import json

import common
import numpy as np

R = common.ROOT / "results"
load = lambda n: json.loads((R / f"{n}.json").read_text())["filas"]
FORMAS = {"lineal": (lambda y: y, lambda z: z), "saturada": (lambda y: -np.log(1 - y), lambda z: 1 - np.exp(-z))}
DESC = {"T": lambda r: r["T"], "T1": lambda r: r["T1"], "N": lambda r: r["N"], "raiz_N": lambda r: r["N"] ** 0.5}


def design(rows, d):
    return np.array([[r["paso"] * DESC[d](r), r["paso_r0"]] for r in rows])


def seen():
    out = []
    for a, b in (("e7_aux_piloto", "e6_piloto"), ("e7_aux_confirmacion", "e6_confirmacion"), ("e7_aux_Dr0_12", "e6_sens_Dr0_12")):
        L = {(r["seed"], r["rytov"], r["bin"]): (1 - np.sqrt(r["eta"]["cota_verdad"]), r["T"]) for r in load(b) if r["snr"] is None}
        for r in load(a):
            y, t = L[r["seed"], r["rytov"], r["bin"]]
            assert abs(t - r["T"]) < 1e-9
            out.append(dict(r, perdida=y))
    return out


def within(rows, y, p):
    """R2 dentro de celda: configuración, Rytov y paso fijos."""
    c = [(r["D_r0"], r["rytov"], r["bin"]) for r in rows]
    s = t = 0
    for k in set(c):
        i = np.array([q == k for q in c])
        s, t = s + ((y[i] - p[i]) ** 2).sum(), t + ((y[i] - y[i].mean()) ** 2).sum()
    return 1 - s / t


if __name__ == "__main__":
    S = seen()
    y = np.array([r["perdida"] for r in S])
    old = np.array([r["D_r0"] == 8 for r in S])
    for f, (g, inv) in FORMAS.items():
        for d in DESC:
            A = design(S, d)
            c = np.linalg.lstsq(A, g(y), rcond=None)[0]
            p = inv(A @ c)
            q = inv(A @ np.linalg.lstsq(A[old], g(y[old]), rcond=None)[0])
            print(f"{f:9s}{d:7s} constantes {c.round(5).tolist()}  RMSE {np.sqrt(np.mean((y-p)**2)):.4f}  R2 dentro de celda {within(S, y, p):.2f}  | ajustada con D/r0=8, RMSE en 12: {np.sqrt(np.mean((y-q)[~old]**2)):.4f}")
