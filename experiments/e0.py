"""E0: un defecto y signo binario. Curva C_K(m_t), KG acoplado frente a puntual y cotas de la sección 5."""
import itertools
import time

from common import meta, pmap, save

import numpy as np

from bovortex import analytic as an, evaluation as ev, fields, lattice, policy as pl, ramp_quadrature as rq

KS, BS, ETAS = [4, 8, 16, 32], [2, 8, 20], [0.3, 0.7, 0.99]
SIG, EPS = [0.1, 0.25, 0.5, 1.0, 1.5], [0.0, 0.001, 0.01, 0.1]
TS = np.array([0, 0.2, 0.4, 0.6, 0.8, 0.95, 1.0])


def curve(a):
    K, b, eta = a
    L = lattice.build_lattice(min(1 / 20, 0.8 / K))
    E = ev.PolarEvaluator(160, 512)
    left = [np.array([0, -0.5, -1.0], complex)]
    C, lo = [], []
    for t in TS:
        f = fields.binary_defect(t, eta, b)
        P, _ = pl.solve_policy(L, f(L.z), K, paths=left)
        C.append(min(E.cost(f, P), rq.ramp_cost_polar(K, b, eta, t)))
        lo.append(rq.circulation_lower_bound(K, b, eta, t))
    return dict(K=K, b=b, eta=eta, C=C, inf=lo)


def gauss(kink, n=40):
    """Cuadratura normal partida en el pico x=kink, donde |tanh| no es derivable."""
    g, w = np.polynomial.legendre.leggauss(n)
    e = np.unique(np.clip(np.r_[-9, np.linspace(-9, 9, 13), kink + np.array([-1, -.1, 0, .1, 1])], -9, 9))
    h, m = np.diff(e) / 2, (e[1:] + e[:-1]) / 2
    x = (m[:, None] + h[:, None] * g).ravel()
    return x, (h[:, None] * w).ravel() * np.exp(-x**2 / 2) / np.sqrt(2 * np.pi)


def secondary_gain(sigma):
    x, w = gauss(-1 / sigma)
    return float(w @ np.abs(np.tanh((1 + sigma * x) / sigma**2)))


def post_cost(C, coef, sigma, n_obs=1):
    """E C_K(m_t') tras n_obs lecturas polares; C se interpola en |t|."""
    r = coef * np.sqrt(n_obs) / sigma
    x, w = gauss(-r)
    t = np.abs(np.tanh(r * (r + x)))
    return float(w @ np.interp(t, TS, C))


if __name__ == "__main__":
    t0 = time.time()
    cur = pmap(curve, itertools.product(KS[::-1], BS, ETAS))
    rows, bad = [], []
    for c in cur:
        K, b, eta, C = c["K"], c["b"], c["eta"], np.array(c["C"])
        assert np.all(np.array(c["inf"]) <= C * (1 + 1e-9))
        for s in SIG:
            coef = eta * np.tanh(b)
            Cq = post_cost(C, coef, s)
            p = float(an.error_probability(b, eta, s))
            for n in (1, 2, 4, 9):                 # cotas de exceso de la sección 5
                pn = float(an.error_probability(b, eta, s, n))
                exc = post_cost(C, coef, s, n) - C[-1]
                lo, hi = 2 * pn * (C[0] - C[-1]), 2 * eta * pn * C[-1] / (1 - eta)
                if not (lo - 1e-6 * C[0] <= exc <= hi + 1e-6 * C[0]):
                    bad.append((K, b, eta, s, n, lo, exc, hi))
            for e in EPS:
                g2 = secondary_gain(s)
                disc = (1 - e) * Cq + e
                sec = (1 - e) * C[0] + e * (1 - g2)
                pick = "disco" if disc <= sec else "secundario"
                rows.append(dict(K=K, b=b, eta=eta, sigma=s, eps=e, C0=C[0], C1=C[-1], EC=Cq, p=p,
                                 riesgo_puntual=sec if e > 0 else None, riesgo_disco=disc, riesgo_acoplado=min(disc, sec),
                                 elige=pick, reduccion=1 - min(disc, sec) / sec,
                                 garantizada=float(an.guaranteed_reduction(an.Witness(K, b, eta, s), e))))
    save("e0", meta(KS=KS, BS=BS, ETAS=ETAS, SIG=SIG, EPS=EPS, TS=TS.tolist()), rows, t0)
    print("violaciones de las cotas de exceso:", len(bad), bad[:3])
    print("eps | fracción que elige disco | reducción mediana [min,max] (todas)")
    for e in EPS:
        r = [x for x in rows if x["eps"] == e]
        d = np.array([x["reduccion"] for x in r])
        print(f"{e:5} | {np.mean([x['elige']=='disco' for x in r]):.2f} | {np.median(d):.3f} [{d.min():.3f},{d.max():.3f}]")
    for x in rows:
        if (x["K"], x["b"], x["eta"], x["sigma"]) == (16, 20, 0.99, 0.25):
            print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in x.items()})
    gap = [1 - np.array(c["inf"]) / np.array(c["C"]) for c in cur]
    print("hueco relativo inf/sup por K:", {K: [round(float(f([g.max() if f is max else np.median(g) for g, c in zip(gap, cur) if c["K"] == K])), 3) for f in (np.median, max)] for K in KS})
