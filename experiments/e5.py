"""E5. Espejo deformable continuo: enfoque de luz coherente a través de un medio que dispersa.

F(z) es el campo complejo en la pupila (speckle desarrollado: gaussiano complejo circular).
u(z) = 4 pi altura(z)/lambda es una superficie real, luego no hay rama que recordar.
La interferencia da y = Re(F e^{-iu}) + ruido, sin armónicos superiores.
El número que manda es K*ell: pendiente máxima por escala de correlación.

O  secuencial con fase y amplitud desconocidas.   e5.py O <semilla_base> <n> <nombre>
T  mapa (K, incertidumbre de fase) de un paso.    e5.py T <semilla_base> <n> <nombre>
"""
import sys
import time

from common import meta, pmap, save

import numpy as np
from scipy.optimize import minimize

import e2
import e4
from bovortex import acquisition as aq, evaluation as ev, lattice, policy as pl, posterior as po, transport as tr

CO = dict(ell=0.3, sigma=0.3, Kl=[1.5, 3.0, 6.0], menu=36, cortes=[8, 16, 24, 32], h_adq=1 / 10, h=1 / 14,
          acoplamiento=0.15, cap=40, fantasias=5)
NAMES = ["rejilla", "max_varianza", "kg_puntual", "kg_biblioteca"]
_t = {}


def tools():
    if not _t:
        _t.update(g=tr.TransportGraph(0.07, 3), la=lattice.build_lattice(CO["h_adq"]), lr=lattice.build_lattice(CO["h"]),
                  E=ev.PolarEvaluator(60, 192))
    return _t["g"], _t["la"], _t["lr"], _t["E"]


# ------------------------------------------------------------------ despliegue
def deploy(lat, g, m, K, mincut=False):
    """Mejor de tres arranques; el mismo para todos los métodos."""
    st = [e4.smoothed_policy(lat, m, K, True).u, np.full(lat.n, np.angle(np.sum(lat.weight * m)))]
    if mincut:
        st.append(pl.mincut_policy(lat, m, K, p=3, span=6 * np.pi)[0])
    return pl.solve_policy(lat, m, K, paths=e2.paths_of(lat, g, m, K), extra=st)[0]


class Mirror:
    """Lámina continua con actuadores en malla cuadrada e influencia gaussiana.

    El paso es 2 pi/K: dos actuadores vecinos separados 2 pi dan una pendiente del orden de K.
    No impone el límite de Lipschitz; es un segundo modelo de hardware, ajeno a la adquisición.
    """

    def __init__(self, K, coupling):
        self.p = 2 * np.pi / K
        n = int(np.ceil(1.5 / self.p + 0.5))
        k = (np.arange(-n, n) + 0.5) * self.p
        X, Y = np.meshgrid(k, k)
        c = (X + 1j * Y).ravel()
        self.c, self.a = c[np.abs(c) < 1 + self.p], np.log(coupling) / self.p**2

    def basis(self, z):
        return np.exp(self.a * np.abs(np.asarray(z)[:, None] - self.c) ** 2)

    def fit(self, lat, m, starts):
        A, W = self.basis(lat.z), lat.weight / np.pi

        def f(c):
            e = m * np.exp(-1j * (A @ c))
            return -W @ e.real, -(W * e.imag) @ A
        best = None
        for u in starts:
            c0 = np.linalg.lstsq(np.sqrt(W + 1e-9)[:, None] * A, np.sqrt(W + 1e-9) * u, rcond=1e-6)[0]
            r = minimize(f, c0, jac=True, method="L-BFGS-B", options=dict(maxiter=150))
            best = r if best is None or r.fun < best.fun else best
        return best.x


# ------------------------------------------------------------------ adquisición
class Coupled:
    """KG con biblioteca persistente: las políticas de pasos previos siguen siendo admisibles."""

    def __init__(self, la, g, K, cap, nf):
        self.lib, self.la, self.g, self.K, self.cap, self.nf = aq.PolicyLibrary(la, K), la, g, K, cap, nf

    def scores(self, gp, zq, uq):
        la, lib, K = self.la, self.lib, self.K
        m, (B, v) = gp.mean(la.z), gp.beta(la.z, zq, uq)
        W = la.weight / np.pi
        if len(lib.U) > self.cap:                                 # conserva las mejores para la media actual
            keep = np.argsort(-(lib.functionals() @ m).real)[:self.cap // 2]
            lib.U = [lib.U[i] for i in keep]
        lib.solve(m, paths=e2.paths_of(la, self.g, m, K), extra=[e4.smoothed_policy(la, m, K, True).u])
        s1 = np.argsort(-kg_fast(lib, m, B))[:self.nf]
        s2 = np.argsort(-aq.pointwise_kg(W, m, B, nodes=4))[:self.nf]
        for q in dict.fromkeys([*s1, *s2]):
            for x in (-1.3, 1.3):
                mm = m + B[:, q] * x
                lib.solve(mm, extra=[e4.smoothed_policy(la, mm, K, True).u])
        return kg_fast(lib, m, B)


def kg_fast(lib, m, B, nodes=8):
    return aq.kg_library_gp(lib, m, B, nodes)


def job_o(a):
    base, seed, Kl = a
    c, K = CO, Kl / CO["ell"]
    g, la, lr, E = tools()
    rng0 = np.random.default_rng([base, seed])
    F = e2.rff(rng0, c["ell"])
    noise = c["sigma"] * rng0.normal(size=max(c["cortes"]))
    FE, FL = F(E.z), F(lr.z)
    M = Mirror(K, c["acoplamiento"])
    ME = M.basis(E.z)
    P = float(E.w @ np.abs(FE))
    val = lambda u: float(E.w @ (FE * np.exp(-1j * u)).real)

    def both(m, mincut=False):
        """Rendimiento con lámina K-Lipschitz y con el espejo de actuadores."""
        p = deploy(lr, g, m, K, mincut)
        cm = M.fit(lr, m, [p.u, e4.smoothed_policy(lr, m, K, True).u])
        return val(p(E.x, E.y)) / P, val(ME @ cm) / P
    o = both(FL, True)
    zq, uq = e2.menu_of(c["menu"])
    # práctica habitual: barrido uniforme, dos cuadraturas por posición, de la malla del presupuesto
    out = dict(seed=seed, Kl=Kl, oraculo=o, valor={}, segundos={})
    W = la.weight / np.pi
    for name in NAMES:
        gp, res, cp, dt = po.VectorGP(c["ell"], 1.0, c["sigma"]), [], None, 0.0
        if name == "rejilla":
            for n in c["cortes"]:
                zz, uu = e2.menu_of(n // 2)
                gp = po.VectorGP(c["ell"], 1.0, c["sigma"])
                for i in range(n):
                    gp = gp.updated(zz[i], uu[i], float((F(zz[i:i + 1])[0] * np.exp(-1j * uu[i])).real) + noise[i])
                res.append(both(gp.mean(lr.z)))
        else:
            cp = Coupled(la, g, K, c["cap"], c["fantasias"])
            Fq = (F(zq) * np.exp(-1j * uq)).real
            for i in range(max(c["cortes"])):
                t = time.time()
                if name == "kg_biblioteca":
                    s = cp.scores(gp, zq, uq)
                else:
                    B, v = gp.beta(la.z, zq, uq)
                    s = v if name == "max_varianza" else aq.pointwise_kg(W, gp.mean(la.z), B)
                q = int(np.argmax(np.round(s, 12)))
                dt += time.time() - t
                gp = gp.updated(zq[q], uq[q], Fq[q] + noise[i])
                if i + 1 in c["cortes"]:
                    res.append(both(gp.mean(lr.z)))
        out["valor"][name], out["segundos"][name] = res, dt / max(c["cortes"])
    return out


def boot(x, q=(.025, .975), n=4000):
    i = np.random.default_rng(0).integers(0, len(x), (n, len(x)))
    return np.quantile(x[i].mean(1), q)


def summary_o(rows):
    for Kl in sorted({r["Kl"] for r in rows}):
        r = [x for x in rows if x["Kl"] == Kl]
        O = np.array([x["oraculo"] for x in r])
        V = {k: np.array([x["valor"][k] for x in r]) for k in NAMES}           # (n, cortes, hardware)
        print(f"--- K ell={Kl}  n={len(r)}  oráculo lámina {O[:, 0].mean():.3f}, espejo {O[:, 1].mean():.3f}")
        for h, nh in enumerate(("lámina", "espejo")):
            for k in NAMES:
                rel = V[k][:, :, h].mean(0) / O[:, h].mean()
                d = ((V["kg_biblioteca"] - V[k])[:, :, h] / O[:, h].mean())
                txt = "" if k == "kg_biblioteca" else f"  biblioteca - este, media de cortes {d.mean():+.4f} {boot(d.mean(1)).round(4)}"
                print(f"{nh:7s}{k:14s} frente al oráculo en n={CO['cortes']}: {rel.round(3)}{txt}")
    print("s/paso", {k: round(float(np.median([r["segundos"][k] for r in rows])), 2) for k in NAMES})


# ------------------------------------------------------------------ T
def job_t(a):
    base, seed, tau, K = a
    old = e4.CR["K"]
    e4.CR["K"] = K
    try:
        return dict(e4.job_r((base, seed, tau)), K=K)
    finally:
        e4.CR["K"] = old


def summary_t(rows):
    print("K tau | puntual, info, biblioteca | biblioteca-puntual [IC95] | coste/P")
    for K in sorted({r["K"] for r in rows}):
        for t in sorted({r["tau"] for r in rows}):
            r = [x for x in rows if x["K"] == K and x["tau"] == t]
            f = {k: np.array([(x["valor"][k] - x["V0"]) / (x["mejor"] - x["V0"]) for x in r]) for k in r[0]["valor"]}
            d = f["kg_biblioteca"] - f["kg_puntual"]
            print(f"{K:3} {t:3} | {f['kg_puntual'].mean():.3f} {f['info_campo'].mean():.3f} {f['kg_biblioteca'].mean():.3f} | {d.mean():+.3f} {boot(d).round(3)}"
                  f" | {np.mean([1 - x['mejor'] / x['P'] for x in r]):.3f}")


if __name__ == "__main__":
    part, base, n, name = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    t0 = time.time()
    if part == "O":
        rows = pmap(job_o, [(base, s, k) for s in range(n) for k in CO["Kl"]])
        save(name, meta(base=base, n=n, **CO), rows, t0)
        summary_o(rows)
    else:
        rows = pmap(job_t, [(base, s, t, K) for K in (4, 8) for s in range(n) for t in (0.0, 0.1, 0.2, 0.4, 0.8)])
        save(name, meta(base=base, n=n, **{**e4.CR, "K": [4, 8]}), rows, t0)
        summary_t(rows)
