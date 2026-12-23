"""E4, exploratorio y posterior a la confirmación. No altera e1-e3.

R  mapa de régimen: hipótesis F_j = g_j F0 exp(i tau psi_j); tau=0 es E1.
D  pares próximos: error de los dos proxies de transporte según K d.
S  comparador terminal: desenvolver la fase por mínimos cuadrados y limitar la pendiente.
I  adquisición por información sobre los óptimos locales en el GP de E2-A.
E  sensibilidad de la confirmación de E1 con una referencia enriquecida con otros arranques.
Uso: e4.py R|D|S|I|E <semilla_base> <n>
"""
import sys
import time

from common import meta, pmap, save

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

import e1
import e2
from bovortex import acquisition as aq, evaluation as ev, fields, lattice, policy as pl, posterior as po, transport as tr

TAUS = [0.0, 0.1, 0.2, 0.4, 0.8]
CR = dict(K=16, J=8, sigma=0.2, escala=1.0, menu=20, h_ref=1 / 20, h_adq=1 / 15, extra=16)


# ------------------------------------------------------------------ R
def job_r(a):
    base, seed, tau = a
    c, K, J = CR, CR["K"], CR["J"]
    rng = np.random.default_rng([base, seed])
    nplus, nminus = e1.CFG["cargas"][seed % 7]
    z, q = fields.random_zeros(rng, nplus, nminus, sep=0.2)
    phase = fields.vortex_phase_field(z, q)
    F = []
    for _ in range(J):
        g, lp = fields.random_log_amplitude(rng, c["escala"]), fields.random_log_amplitude(rng, 1.0)
        F.append(fields.memoized(fields.Field(lambda x, g=g, lp=lp: g(x) * phase(x) * np.exp(1j * tau * np.log(lp(x))))))
    post, w0 = po.FiniteMixture(F), np.full(J, 1 / J)
    zq = e1.sunflower(c["menu"])
    th = np.angle(post.mean(zq))
    menu = [(p, t + d) for d in (0, np.pi / 2) for p, t in zip(zq, th)]
    G = tr.TransportGraph(0.07, 3)

    def build(lat, plist):
        lib, M = aq.PolicyLibrary(lat, K), np.array([f(lat.z) for f in F])
        for p in plist:
            m = p @ M
            lib.solve(m, paths=e2.paths_of(lat, G, m, K))
        return lib, M
    fut = []
    for _ in range(c["extra"]):
        zz, uu = menu[rng.integers(len(menu))]
        fut.append(post.updated(zz, uu, post.coefs(zz, uu)[rng.integers(J)] + c["sigma"] * rng.normal(), c["sigma"]).w)
    E = ev.PolarEvaluator(100, 320)
    FE = np.array([f(E.z) for f in F])
    ref, _ = build(lattice.build_lattice(c["h_ref"]), [*np.eye(J), w0, *fut])
    A = np.array([(FE * np.exp(-1j * ref.lat.interpolate(u, E.x, E.y))).real @ E.w for u in ref.U])
    val, V0 = aq.kg_library_mixture(A, post, menu, c["sigma"], 0.1), float((A @ w0).max())
    lat = lattice.build_lattice(c["h_adq"])
    lib, M = build(lat, [*np.eye(J), w0])
    W = lat.weight / np.pi
    fan = [post.fantasies(*mq, c["sigma"]) for mq in menu]
    acq = dict(kg_puntual=np.array([pr @ (np.abs(Q @ M) @ W) for Q, pr in fan]) - np.abs(w0 @ M) @ W,
               max_varianza=np.array([post.coefs(*mq).var() for mq in menu]),
               info_campo=np.array([pr @ np.sum(Q * np.log(np.maximum(Q, 1e-300) * J), 1) for Q, pr in fan]),
               kg_biblioteca=aq.kg_library_mixture((lib.functionals() @ M.T).real, post, menu, c["sigma"]))
    v = {k: float(val[int(np.argmax(s))]) for k, s in acq.items()}
    if tau == 0:
        v["kg_puntual"] = float(val[:c["menu"]].mean())     # empate exacto: al azar entre alineadas
    P = float(np.mean(np.abs(FE) @ E.w))
    return dict(seed=seed, tau=tau, V0=V0, mejor=float(val.max()), P=P, valor=v, aleatoria=float(val.mean()),
                ganancia_puntual=float(acq["kg_puntual"].max()))


# ------------------------------------------------------------------ D
def job_d(a):
    d, K = a
    z, q = np.array([-d / 2 + 0.2j, d / 2 + 0.2j]), np.array([1, -1])
    f = fields.vortex_phase_field(z, q)
    G = tr.TransportGraph(0.02, 5)
    L = lattice.build_lattice(min(1 / 24, 0.8 / K, d / 4) if d >= 0.1 else 1 / 45)
    A, B = (G.solve(w, z, q) for w in (tr.weight_limit(f), tr.weight_finite(f, K)))
    E = ev.PolarEvaluator(240, 800)
    c = min(E.cost(f, pl.solve_policy(L, f(L.z), K, paths=p)[0]) for p in (A.paths, B.paths, []))
    return dict(d=d, K=K, coste=c, limite=2 * np.pi * A.value / K, finito=2 * np.pi * B.value)


# ------------------------------------------------------------------ S
def smoothed_policy(lat, m, K, weighted):
    """Desenvolvimiento de fase por mínimos cuadrados y contracción hasta pendiente K."""
    I = lat.index
    i = np.concatenate([I[:-1].ravel(), I[:, :-1].ravel()])
    j = np.concatenate([I[1:].ravel(), I[:, 1:].ravel()])
    ok = (i >= 0) & (j >= 0)
    i, j = i[ok], j[ok]
    th = np.angle(m)
    w = np.minimum(np.abs(m[i]), np.abs(m[j])) ** 2 + 1e-6 if weighted else np.ones(i.size)
    r = np.arange(i.size)
    D = sp.csr_matrix((np.r_[-np.ones(r.size), np.ones(r.size)], (np.r_[r, r], np.r_[i, j])), (r.size, lat.n))
    A = (D.T.multiply(w) @ D + 1e-9 * sp.eye(lat.n)).tocsc()
    u = spsolve(A, D.T @ (w * pl._wrap(th[j] - th[i])))
    u += np.angle(np.sum(lat.weight * m * np.exp(-1j * u)))       # mejor constante
    return pl.Policy(lat, pl.feasible(lat, u, K), K)


def job_s(a):
    base, seed = a
    rng = np.random.default_rng([base, seed])
    np_, nm = e1.CFG["cargas"][seed % 7]
    z, q = fields.random_zeros(rng, np_, nm, sep=0.2)
    f = fields.with_amplitude(fields.vortex_phase_field(z, q), fields.random_log_amplitude(rng))
    K, L, G, E = 20, lattice.build_lattice(1 / 25), tr.TransportGraph(0.05, 4), ev.PolarEvaluator(140, 400)
    B = G.solve(tr.weight_finite(f, K), z, q)
    P, _ = pl.solve_policy(L, f(L.z), K, paths=B.paths)
    S = {n: smoothed_policy(L, f(L.z), K, n == "suavizado_ponderado") for n in ("suavizado", "suavizado_ponderado")}
    S["suavizado_mas_ascenso"] = pl.Policy(L, pl.polish(L, f(L.z), K, S["suavizado_ponderado"].u)[0], K)
    assert all(p.max_gradient <= K * (1 + 1e-9) for p in S.values())
    return dict(seed=seed, cota=2 * np.pi * B.value, cortes=E.cost(f, P), P=E.pointwise(f), **{n: E.cost(f, p) for n, p in S.items()})


# ------------------------------------------------------------------ I
def _entropy_table():
    """Entropía de arg(F), F ~ N(kappa, I_2), en función de kappa."""
    k = np.linspace(0, 12, 241)
    t = 2 * np.pi * np.arange(720) / 720
    from scipy.special import ndtr
    c = k[:, None] * np.cos(t)
    p = np.exp(-k[:, None]**2 / 2) / (2 * np.pi) + c * ndtr(c) * np.exp(-(k[:, None] * np.sin(t))**2 / 2) / np.sqrt(2 * np.pi)
    return k, -(p * np.log(np.maximum(p, 1e-300))).sum(1) * 2 * np.pi / 720


def component_var(gp, z):
    """Varianza posterior media de las dos componentes de F(z)."""
    Kz, s2 = gp.k(z, gp.z), 0
    for d in (0, np.pi / 2):
        C = Kz * np.cos(gp.u - d)
        s2 = s2 + (gp.var - np.sum(C * po.cho_solve(gp._cho, C.T).T, 1)) / 2
    return s2


def local_info(gp, zq, uq, la, nodes=5):
    """Reducción esperada de int rho H(arg F(z)); covarianza futura aproximada como isótropa."""
    k, H = _entropy_table()
    ent = lambda m, s2: np.interp(np.abs(m) / np.sqrt(np.maximum(s2, 1e-9)), k, H)
    m, (B, _), s2 = gp.mean(la.z), gp.beta(la.z, zq, uq), component_var(gp, la.z)
    x, g = np.polynomial.hermite_e.hermegauss(nodes)
    W, g = la.weight / np.pi, g / g.sum()
    h0 = W @ ent(m, s2)
    return np.array([h0 - sum(gi * (W @ ent(m + B[:, q] * xi, s2 - np.abs(B[:, q])**2 / 2)) for xi, gi in zip(x, g))
                     for q in range(zq.size)])


def job_i(a):
    """Misma generación que e2.job_a, con la adquisición añadida."""
    base, seed = a
    keep = e2.acquire
    names = e2.NAMES[:]
    try:
        e2.NAMES[:] = ["aleatoria", "max_varianza", "kg_puntual", "info_optimos", "kg_biblioteca"]
        e2.acquire = lambda name, gp, zq, uq, c, rng, la, g: (local_info(gp, zq, uq, la) if name == "info_optimos"
                                                             else keep(name, gp, zq, uq, c, rng, la, g))
        return e2.job_a((base, seed))
    finally:
        e2.acquire, e2.NAMES[:] = keep, names


# ------------------------------------------------------------------ E
class RichLibrary(aq.PolicyLibrary):
    """Solo en la malla de referencia: añade el arranque suavizado a cada solución."""

    def solve(self, m, paths=None, extra=()):
        if abs(self.lat.h - e1.CFG["h_ref"]) < 1e-12:
            extra = [*extra, smoothed_policy(self.lat, m, self.K, True).u]
        return super().solve(m, paths=paths, extra=extra)


def job_e(a):
    keep = aq.PolicyLibrary
    aq.PolicyLibrary = RichLibrary
    try:
        return e1.job(a)
    finally:
        aq.PolicyLibrary = keep


if __name__ == "__main__":
    part, base, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    M = meta(base=base, n=n, parte=part, exploratorio=True, **(CR if part == "R" else {}))
    if part == "R":
        rows = pmap(job_r, [(base, s, t) for s in range(n) for t in TAUS])
        save("e4_regimen", M, rows, t0)
        print("tau | fracción alcanzable: puntual [IC95], info_campo, biblioteca | pareada biblioteca-puntual [IC95]")
        for t in TAUS:
            r = [x for x in rows if x["tau"] == t]
            f = {k: np.array([(x["valor"][k] - x["V0"]) / (x["mejor"] - x["V0"]) for x in r]) for k in r[0]["valor"]}
            d = f["kg_biblioteca"] - f["kg_puntual"]
            print(f"{t:3} | {f['kg_puntual'].mean():.3f} {e2.boot(f['kg_puntual']).round(3)} {f['info_campo'].mean():.3f} {f['kg_biblioteca'].mean():.3f} | {d.mean():+.3f} {e2.boot(d).round(3)}"
                  f" | mejora posible/P {np.mean([(x['mejor']-x['V0'])/x['P'] for x in r]):.4f}")
    elif part == "E":
        rows = pmap(job_e, [(base, s) for s in range(n)])
        save("e1_sensibilidad", M, rows, t0)
        e1.summary(rows)
    elif part == "D":
        rows = pmap(job_d, [(d, K) for d in (0.05, 0.1, 0.2, 0.4, 0.8) for K in (32, 16, 8)])
        save("e4_dipolos", M, rows, t0)
        for x in sorted(rows, key=lambda x: x["d"] * x["K"]):
            print(f"Kd={x['d']*x['K']:5.1f} d={x['d']:.2f} K={x['K']:2d} coste={x['coste']:.2e} límite/coste={x['limite']/x['coste']:.2f} finito/coste={x['finito']/x['coste']:.2f}")
    elif part == "S":
        rows = pmap(job_s, [(base, s) for s in range(n)])
        save("e4_suavizado", M, rows, t0)
        for k in ("suavizado", "suavizado_ponderado", "suavizado_mas_ascenso"):
            r = np.array([x[k] / x["cortes"] for x in rows])
            print(f"{k:22s} coste/coste(cortes): mediana {np.median(r):.2f} [mín {r.min():.2f}, máx {r.max():.2f}]")
        print("coste(cortes)/cota mediana", np.median([x["cortes"] / x["cota"] for x in rows]).round(3))
    else:
        rows = pmap(job_i, [(base, s) for s in range(n)])
        save("e4_info_optimos", M, rows, t0)
        for k in rows[0]["valor"]:
            x = np.array([r["valor"][k] / r["mejor"] for r in rows])
            print(f"{k:14s} fracción {x.mean():.3f} {e2.boot(x).round(3)}")
