"""Comprobación de K C_K -> 2 pi T y del sándwich a K finito en campos con varios ceros."""
import sys
import time

from common import meta, pmap, save

import numpy as np

from bovortex import evaluation as ev, fields, lattice, policy as pl, transport as tr

KS = [8, 16, 32, 64]


def job(a):
    seed, K = a
    rng = np.random.default_rng([2026, seed])
    nplus, nminus = [(1, 0), (1, 1), (2, 1), (2, 2), (3, 2), (3, 0)][seed % 6]
    z, q = fields.random_zeros(rng, nplus, nminus)
    f = fields.with_amplitude(fields.vortex_phase_field(z, q), fields.random_log_amplitude(rng, 0.6))
    G = tr.TransportGraph(0.03, 5)
    A = G.solve(tr.weight_limit(f), z, q)
    B = G.solve(tr.weight_finite(f, K), z, q)
    L = lattice.build_lattice(min(1 / 20, 0.8 / K))
    t = time.time()
    best = np.inf
    for paths in (A.paths, B.paths):
        P, _ = pl.solve_policy(L, f(L.z), K, paths=paths)
        c = ev.PolarEvaluator(200, 720).cost(f, P)
        best = min(best, c)
    return dict(seed=seed, K=K, n_mas=nplus, n_menos=nminus, dosPiT=2 * np.pi * A.value,
                KC_inf=K * 2 * np.pi * B.value, KC_sup=K * best, grad_rel=P.max_gradient / K,
                segundos=time.time() - t)


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    t0 = time.time()
    rows = pmap(job, [(s, K) for K in KS[::-1] for s in range(n)])
    save("teorema", meta(n=n, KS=KS), rows, t0)
    print("K  | KC_inf/2piT  med [min,max] | KC_sup/2piT  med [min,max] | hueco relativo med, max")
    for K in KS:
        r = [x for x in rows if x["K"] == K]
        lo = np.array([x["KC_inf"] / x["dosPiT"] for x in r])
        up = np.array([x["KC_sup"] / x["dosPiT"] for x in r])
        g = 1 - lo / up
        print(f"{K:3d}| {np.median(lo):.3f} [{lo.min():.3f},{lo.max():.3f}] | {np.median(up):.3f} [{up.min():.3f},{up.max():.3f}] | {np.median(g):.3f}, {g.max():.3f}")
