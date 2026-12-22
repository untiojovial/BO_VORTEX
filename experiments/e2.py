"""E2: fase y amplitud desconocidas con GP vectorial.

A) un paso, valor esperado de todas las consultas bajo el modelo.
B) secuencial con error de especificación (escala y segundo armónico en la recompensa).
Uso: e2.py A|B <semilla_base> <n> [nombre]
"""
import sys
import time

from common import meta, pmap, save

import numpy as np

from bovortex import acquisition as aq, charges, evaluation as ev, lattice, policy as pl, posterior as po, transport as tr

CFG = dict(K=12, sigma=0.2, ell=0.5, n0=10, h=1 / 14, h_adq=1 / 12, menu=24, solves_adq=16)
CFB = dict(K=12, sigma=0.2, ell=0.5, n0=4, pasos=5, h=1 / 14, h_adq=1 / 12, menu=16, solves_adq=12)
SCEN = {"bien": (0.5, 0.0), "escala": (0.3, 0.0), "armonico": (0.5, 0.3)}
_c = {}


def tools(h_adq, h, K):
    if not _c:
        _c.update(g=tr.TransportGraph(0.07, 3), la=lattice.build_lattice(h_adq), lr=lattice.build_lattice(h),
                  E=ev.PolarEvaluator(80, 256))
    return _c["g"], _c["la"], _c["lr"], _c["E"]


def paths_of(lat, g, m, K):
    zs, qs = charges.locate(lat, m)
    ok = np.abs(qs) == 1
    if not ok.any():
        return []
    w = np.abs(m) / np.pi / (K + aq.nodal_phase_speed(lat, m))
    c = 1 - 1e-9
    return g.solve(lambda z: lat.interpolate(w, z.real * c, z.imag * c), zs[ok], qs[ok]).paths


def rff(rng, ell, n=300):
    om = rng.normal(size=(n, 2)) / ell
    ph, a = 2 * np.pi * rng.random(n), (rng.normal(size=n) + 1j * rng.normal(size=n)) * np.sqrt(2 / n)
    def f(z):
        z = np.asarray(z, complex)
        return np.cos(z.real[..., None] * om[:, 0] + z.imag[..., None] * om[:, 1] + ph) @ a
    return f


def sun(n, r=0.95):
    k = np.arange(n) + 0.5
    return r * np.sqrt(k / n) * np.exp(1j * np.pi * (1 + 5**0.5) * k)


def disk(rng, n):
    return np.sqrt(rng.random(n)) * np.exp(2j * np.pi * rng.random(n))


def menu_of(n):
    z = sun(n)
    return np.r_[z, z], np.r_[np.zeros(n), np.full(n, np.pi / 2)]


def acquire(name, gp, zq, uq, cfg, rng, la, g):
    """Devuelve la puntuación de cada consulta; solo usa el posterior."""
    m, (B, v) = gp.mean(la.z), gp.beta(la.z, zq, uq)
    W = la.weight / np.pi
    if name == "aleatoria":
        return rng.random(zq.size)
    if name == "max_varianza":
        return v
    if name == "kg_puntual":
        return aq.pointwise_kg(W, m, B)
    if name.startswith("transporte"):
        return aq.proxy_kg_gp(aq.TransportProxy(la, g, cfg["K"], finite=name.endswith("K")), W, m, B)
    if name == "kg_biblioteca":
        lib = aq.PolicyLibrary(la, cfg["K"])
        lib.solve(m, paths=paths_of(la, g, m, cfg["K"]))
        # fantasías en las consultas con más KG puntual o más varianza
        s = np.argsort(-aq.pointwise_kg(W, m, B))[:cfg["solves_adq"] // 2]
        for q in s:
            for x in (-1.3, 1.3):
                mm = m + B[:, q] * x
                lib.solve(mm, paths=paths_of(la, g, mm, cfg["K"]))
        return aq.kg_library_gp(lib, m, B)
    raise ValueError(name)


NAMES = ["aleatoria", "max_varianza", "kg_puntual", "transporte_limite", "transporte_K", "kg_biblioteca"]


def job_a(a):
    base, seed = a
    c = CFG
    g, la, lr, _ = tools(c["h_adq"], c["h"], c["K"])
    rng = np.random.default_rng([base, seed])
    F, gp = rff(rng, c["ell"]), po.VectorGP(c["ell"], 1.0, c["sigma"])
    for z in disk(rng, c["n0"]):
        u = 2 * np.pi * rng.random()
        gp = gp.updated(z, u, po.observe(F, z, u, c["sigma"], rng))
    zq, uq = menu_of(c["menu"])
    m, (B, _) = gp.mean(lr.z), gp.beta(lr.z, zq, uq)
    ref = aq.PolicyLibrary(lr, c["K"])
    ref.solve(m, paths=paths_of(lr, g, m, c["K"]))
    for q in range(zq.size):
        for x in (-1.2, 1.2):
            mm = m + B[:, q] * x
            ref.solve(mm, paths=paths_of(lr, g, mm, c["K"]))
    val = aq.kg_library_gp(ref, m, B)
    W = lr.weight / np.pi
    out = dict(seed=seed, mejor=float(val.max()), media=float(val.mean()), C=float(W @ np.abs(m) - (ref.functionals() @ m).real.max()),
               P=float(W @ np.abs(m)), cargas=int(charges.locate(lr, m)[0].size), valor={}, segundos={})
    for k in NAMES:
        t = time.time()
        s = acquire(k, gp, zq, uq, c, rng, la, g)
        out["segundos"][k] = time.time() - t
        out["valor"][k] = float(val.mean() if k == "aleatoria" else val[int(np.argmax(s))])
    return out


def job_b(a):
    base, seed, scen = a
    c = CFB
    g, la, lr, E = tools(c["h_adq"], c["h"], c["K"])
    ell, amp2 = SCEN[scen]
    rng0 = np.random.default_rng([base, seed])
    F, H = rff(rng0, ell), rff(rng0, ell)
    z0, u0, e0 = disk(rng0, c["n0"]), 2 * np.pi * rng0.random(c["n0"]), rng0.normal(size=c["n0"] + c["pasos"])
    reward = lambda z, u: (F(z) * np.exp(-1j * u)).real + amp2 * (H(z) * np.exp(-2j * u)).real
    FE, HE = F(E.z), H(E.z)

    def deployed(P):
        u = P(E.x, E.y)
        return float(E.w @ ((FE * np.exp(-1j * u)).real + amp2 * (HE * np.exp(-2j * u)).real))
    mF = F(lr.z)
    orc = max(deployed(pl.solve_policy(lr, mF, c["K"], paths=paths_of(lr, g, mF, c["K"]))[0]), -np.inf)
    zq, uq = menu_of(c["menu"])
    out = dict(seed=seed, escenario=scen, oraculo=orc, P=float(E.w @ np.abs(FE)), valor={}, segundos={})
    for k in NAMES:
        rng = np.random.default_rng([base, seed, 77])
        gp = po.VectorGP(c["ell"], 1.0, c["sigma"])
        for i in range(c["n0"]):
            gp = gp.updated(z0[i], u0[i], float(reward(z0[i:i + 1], u0[i])[0]) + c["sigma"] * e0[i])
        t = time.time()
        for s in range(c["pasos"]):
            q = int(np.argmax(acquire(k, gp, zq, uq, c, rng, la, g)))
            gp = gp.updated(zq[q], uq[q], float(reward(zq[q:q + 1], uq[q])[0]) + c["sigma"] * e0[c["n0"] + s])
        out["segundos"][k] = (time.time() - t) / c["pasos"]
        m = gp.mean(lr.z)
        out["valor"][k] = deployed(pl.solve_policy(lr, m, c["K"], paths=paths_of(lr, g, m, c["K"]))[0])
    return out


def boot(x, n=2000):
    i = np.random.default_rng(0).integers(0, len(x), (n, len(x)))
    return np.quantile(x[i].mean(1), [.025, .975])


if __name__ == "__main__":
    part, base, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    name = sys.argv[4] if len(sys.argv) > 4 else f"e2{part.lower()}_piloto"
    t0 = time.time()
    if part == "A":
        rows = pmap(job_a, [(base, s) for s in range(n)])
        save(name, meta(base=base, n=n, **CFG), rows, t0)
        print(f"cargas mediana {np.median([r['cargas'] for r in rows])}, C/P mediana {np.median([r['C']/r['P'] for r in rows]):.3f}")
        for k in NAMES:
            x = np.array([r["valor"][k] / r["mejor"] for r in rows])
            d = np.array([(r["valor"][k] - r["valor"]["kg_puntual"]) / r["mejor"] for r in rows])
            print(f"{k:18s} fracción {x.mean():.3f} {boot(x).round(3)}  peor que KG puntual {np.mean(d < -1e-9):.2f}, mejor {np.mean(d > 1e-9):.2f}  s={np.median([r['segundos'][k] for r in rows]):.2f}")
    else:
        rows = pmap(job_b, [(base, s, e) for s in range(n) for e in SCEN])
        save(name, meta(base=base, n=n, **CFB), rows, t0)
        for e in SCEN:
            r = [x for x in rows if x["escenario"] == e]
            print(f"--- {e} (n={len(r)}), oráculo {np.mean([x['oraculo'] for x in r]):.3f}")
            for k in NAMES:
                x = np.array([y["oraculo"] - y["valor"][k] for y in r])
                d = np.array([y["valor"][k] - y["valor"]["kg_puntual"] for y in r])
                print(f"{k:18s} exceso {x.mean():.4f}  ventaja pareada sobre KG puntual {d.mean():+.4f} {boot(d).round(4)}  s/paso={np.median([y['segundos'][k] for y in r]):.2f}")
