"""E7. Ley de pérdida de un espejo continuo: ¿vale la misma en configuraciones nuevas y hace falta el transporte?

Por campo y paso guarda la pérdida de amplitud y tres descriptores medidos en la cámara sin ruido:
T (corte con peso |F|), T1 (longitud de corte sin peso, optimizada aparte) y N (vórtices).
Uso: e7.py <semilla_base> <n> <nombre> <D/r0,...> <Rytov,...> <píxeles,...> [solo] [ancho]
`solo` omite la pérdida; `ancho` usa un dominio de 7,2 radios con el mismo paso de malla.
"""
import sys
import time

from common import meta, pmap, save

import numpy as np

import e6
from bovortex import reconstruct as rc, turbulence as tb


def cut(cam, F, w):
    d = cam.D @ rc.min_cost_flow_phase(cam, F, w)
    return float(cam.edge(w) @ np.abs(np.rint((d - rc.wrap(d)) / rc.TAU)) / (w.sum() * cam.px))


def job(a):
    base, seed, D, ry, bins, full = a
    x, U = tb.pupil_field(np.random.default_rng([base, seed]), ry, D, e6.C6["N"], e6.C6["L"])
    out = []
    for k in bins:
        cam, M, A, ok, AE = e6.optics(k)
        F, FE = cam.sample(x, U), U[ok]
        r = dict(seed=seed, D_r0=D, rytov=ry, bin=k, paso=M.pitch, paso_r0=M.pitch * D / 2, T=cut(cam, F, np.abs(F)), T1=cut(cam, F, np.ones(cam.n)),
                 N=int(np.abs(np.rint(cam.Curl @ rc.wrap(cam.D @ np.angle(F)) / rc.TAU))[:-1].sum()), intensidad=float(np.mean(np.abs(FE) ** 2)))
        if full:
            c = e6.surfaces(cam, A, F, M.pitch, e6.C6["iter"])[0]["optimo_local"]
            r["perdida"] = 1 - np.sqrt(rc.efficiency(FE, AE @ rc.optimise(AE, FE, [c], 60)))
        out.append(r)
    return out


if __name__ == "__main__":
    base, n, name = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    D, ry, bins = ([t(v) for v in s.split(",")] for t, s in zip((float, float, int), sys.argv[4:7]))
    full = "solo" not in sys.argv
    if "ancho" in sys.argv:
        e6.C6.update(N=768, L=7.2)
    t0 = time.time()
    rows = [r for b in pmap(job, [(base, s, d, y, bins, full) for s in range(n) for d in D for y in ry]) for r in b]
    save(name, meta(base=base, n=n, D_r0=D, rytov=ry, bins=bins, N=e6.C6["N"], L=e6.C6["L"]), rows, t0)
