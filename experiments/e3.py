"""E3: orientación de herramienta. ¿Vale el primer armónico? ¿Sobrevive el coste sin el contrato sin memoria?

1) Recompensa geométrica: el vástago inclinado sale de z con acimut a; la calidad crece con la
   holgura a postes fijos. Se ajusta media + primer armónico con la mitad de los ángulos y se mide
   el residuo en la otra mitad.
2) Campos con defectos: mismas trayectorias y mismo límite de giro por unidad de recorrido para
   política sin memoria, controlador con memoria y selector de dos ramas con histéresis.
"""
import sys
import time

from common import meta, pmap, save

import numpy as np

from bovortex import fields, lattice, policy as pl, transport as tr

CFG = dict(K=16, n_tray=400, paso=0.004, postes=[1, 2, 3, 5], alcance=1.0)


def clearance_reward(z, a, posts, radius, reach, soft):
    """tanh(holgura/soft) del segmento z -> z + reach e^{ia} respecto a los postes."""
    d = np.exp(1j * a)
    best = np.full(np.broadcast(z, a).shape, np.inf)
    for c, r in zip(posts, radius):
        s = np.clip(((c - z) * np.conj(d)).real, 0, reach)
        best = np.minimum(best, np.abs(z + s * d - c) - r)
    return np.tanh(best / soft)


def harmonic_job(a):
    base, seed = a
    rng = np.random.default_rng([base, seed, 1])
    n = CFG["postes"][seed % 4]
    posts = 0.7 * np.sqrt(rng.random(n)) * np.exp(2j * np.pi * rng.random(n))
    radius = rng.uniform(0.05, 0.12, n)
    out = []
    ang = 2 * np.pi * np.arange(64) / 64
    z = np.sqrt(rng.random(1500)) * np.exp(2j * np.pi * rng.random(1500))
    z = z[np.min(np.abs(z[:, None] - posts) - radius, axis=1) > 0]
    for soft in (0.1, 0.3, 1.0):
        R = clearance_reward(z[:, None], ang[None], posts, radius, CFG["alcance"], soft)
        X = lambda t: np.c_[np.ones(t.size), np.cos(t), np.sin(t)]
        coef = np.linalg.lstsq(X(ang[::2]), R[:, ::2].T, rcond=None)[0]
        pred, test = (X(ang[1::2]) @ coef).T, R[:, 1::2]
        dev = test - test.mean(1, keepdims=True)
        # pérdida de decidir con el armónico frente al mejor ángulo real
        pick = np.argmax((X(ang) @ coef).T, 1)
        out.append(dict(seed=seed, postes=n, soft=soft, r2=float(1 - ((test - pred)**2).sum() / (dev**2).sum()),
                        residuo_rel=float(np.sqrt(((test - pred)**2).mean() / (dev**2).mean())),
                        perdida_decision=float((R.max(1) - R[np.arange(len(z)), pick]).mean() / (R.max(1) - R.mean(1)).mean())))
    return out


def control_job(a):
    base, seed = a
    rng = np.random.default_rng([base, seed, 2])
    np_, nm = [(1, 0), (1, 1), (2, 1), (2, 2)][seed % 4]
    z, q = fields.random_zeros(rng, np_, nm)
    f = fields.with_amplitude(fields.vortex_phase_field(z, q), fields.random_log_amplitude(rng, 0.6))
    K, ds = CFG["K"], CFG["paso"]
    L = lattice.build_lattice(1 / 24)
    G = tr.TransportGraph(0.05, 4)
    pol = [pl.solve_policy(L, f(L.z), K, paths=G.solve(w, z, q).paths)[0]
           for w in (tr.weight_finite(f, K), lambda x: 1 / np.abs(f(x) + 1e-2))]   # la 2.ª rama usa otros cortes
    loss = np.zeros(3)
    tot = 0.0
    for _ in range(CFG["n_tray"]):
        p, s = np.exp(2j * np.pi * rng.random(2))
        n = max(int(abs(s - p) / ds), 2)
        t = (p + (s - p) * (np.arange(n) + 0.5) / n) * 0.999
        F = f(t)
        th, A = np.angle(F), np.abs(F)
        U = [P(t.real, t.imag) for P in pol]
        lim = K * abs(s - p) / n
        u, v, k = th[0], th[0], 0
        lm = lb = 0.0
        for i in range(n):
            u += np.clip(pl._wrap(th[i] - u), -lim, lim)
            e = [1 - np.cos(U[j][i] - th[i]) for j in (0, 1)]
            if e[1 - k] < e[k] - 0.3:                       # histéresis
                k = 1 - k
            v += np.clip(pl._wrap(U[k][i] - v), -lim, lim)
            lm += A[i] * (1 - np.cos(u - th[i]))
            lb += A[i] * (1 - np.cos(v - th[i]))
        loss += np.array([np.sum(A * (1 - np.cos(U[0] - th))), lm, lb])
        tot += A.sum()
    return dict(seed=seed, defectos=np_ + nm, sin_memoria=loss[0] / tot, con_memoria=loss[1] / tot, dos_ramas=loss[2] / tot)


if __name__ == "__main__":
    base, n = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    H = sum(pmap(harmonic_job, [(base, s) for s in range(4 * n)]), [])
    C = pmap(control_job, [(base, s) for s in range(n)])
    save(sys.argv[3] if len(sys.argv) > 3 else "e3_piloto", meta(base=base, n=n, **CFG), {"armonico": H, "control": C}, t0)
    print("suavidad | R2 reservado mediana [min,max] | residuo/desv | pérdida relativa al decidir con el armónico")
    for s in (0.1, 0.3, 1.0):
        r = [x for x in H if x["soft"] == s]
        g = lambda k: np.array([x[k] for x in r])
        print(f"{s:5} | {np.median(g('r2')):.3f} [{g('r2').min():.3f},{g('r2').max():.3f}] | {np.median(g('residuo_rel')):.3f} | {np.median(g('perdida_decision')):.3f}")
    for k in ("sin_memoria", "con_memoria", "dos_ramas"):
        x = np.array([r[k] for r in C])
        print(f"{k:12s} pérdida relativa media {x.mean():.4f}  mediana {np.median(x):.4f}")
