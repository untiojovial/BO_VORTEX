"""Comprobación posterior a E7: ¿predice el recuento de vórtices si se le dan exponentes libres?

Se ajusta solo con los datos de E6 y se evalúa en E7. No es un contraste: se pensó al ver la figura 5c.
"""
import numpy as np
from scipy.optimize import least_squares

from ajuste_ley import FORMAS, load, seen, within

A, B = seen(), [r for r in load("e7_confirmacion") if r["paso_r0"] <= 1.5]
col = lambda R, k: np.array([r[k] for r in R], float)
y, z = col(A, "perdida"), col(B, "perdida")
s = col(B, "seed")
i = np.random.default_rng(12345).integers(0, 40, (10_000, 40))
mse = lambda p: np.array([np.mean((z - p)[s == k] ** 2) for k in np.unique(s)])


def fit(name, model, x0):
    best = None
    for f, (g, inv) in FORMAS.items():
        r = least_squares(lambda c: inv(model(A, c)) - y, x0)
        if best is None or r.cost < best[0]:
            best = (r.cost, f, r.x, inv(model(B, r.x)))
    _, f, c, p = best
    print(f"{name:34s}{f:9s} constantes {np.round(c, 3).tolist()} RMSE E6 {np.sqrt(2 * best[0] / len(y)):.4f} E7 {np.sqrt(np.mean((z - p) ** 2)):.4f} R2 dentro de celda E7 {within(B, z, p):.2f}")
    return mse(p)


d, r0 = (lambda R: col(R, "paso")), (lambda R: 2 / col(R, "D_r0"))
T = fit("T, exponentes fijos", lambda R, c: c[0] * d(R) * col(R, "T") + c[1] * d(R) / r0(R), [1, 0.08])
Tq = fit("T, exponentes libres", lambda R, c: c[0] * d(R) ** c[2] * col(R, "T") ** c[3] + c[1] * (d(R) / r0(R)) ** c[4], [1, 0.08, 1, 1, 1])
L = fit("longitud sin peso, exponentes libres", lambda R, c: c[0] * d(R) ** c[2] * col(R, "T1") ** c[3] + c[1] * (d(R) / r0(R)) ** c[4], [0.6, 0.08, 1, 1, 1])
N = fit("recuento, exponente de N libre", lambda R, c: c[0] * d(R) * col(R, "N") ** c[2] + c[1] * d(R) / r0(R), [0.1, 0.03, 0.5])
Nq = fit("recuento, todos libres", lambda R, c: c[0] * d(R) ** c[2] * col(R, "N") ** c[3] + c[1] * (d(R) / r0(R)) ** c[4], [0.1, 0.05, 1, 0.5, 1])
for n, t in (("recuento libre - T fijos", T), ("recuento libre - T libres", Tq)):
    b = np.sqrt(Nq[i].mean(1)) - np.sqrt(t[i].mean(1))
    print(f"{n}: {np.sqrt(Nq.mean()) - np.sqrt(t.mean()):+.4f}  IC95 {np.quantile(b, [0.025, 0.975]).round(4).tolist()}")
