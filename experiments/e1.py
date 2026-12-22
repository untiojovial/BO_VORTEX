"""E1: varios defectos de fase conocida y amplitud incierta entre J hipótesis.

Valor de un paso exacto para todas las consultas del menú: riesgo(q)=E P(F)-E V_K(m'_q).
La referencia usa otra malla, otra biblioteca y otra cuadratura que las adquisiciones.
Uso: e1.py <semilla_base> <n_familias> [nombre]
"""
import sys
import time

from common import meta, pmap, save

import numpy as np

from bovortex import acquisition as aq, evaluation as ev, fields, lattice, policy as pl, posterior as po, transport as tr

CFG = dict(K=20, J=8, sigma=0.2, escala=1.0, menu=36, sep=0.2, h_ref=1 / 25, h_adq=1 / 18, paso_ref=0.1, paso_adq=1.0,
           cargas=[(1, 0), (2, 0), (1, 1), (2, 1), (2, 2), (3, 1), (3, 2)])


def sunflower(n, r=0.95):
    k = np.arange(n) + 0.5
    return r * np.sqrt(k / n) * np.exp(1j * np.pi * (1 + 5**0.5) * k)


def job(a):
    base, seed = a
    c, K = CFG, CFG["K"]
    rng = np.random.default_rng([base, seed])
    nplus, nminus = c["cargas"][seed % len(c["cargas"])]
    z, q = fields.random_zeros(rng, nplus, nminus, sep=c["sep"])
    phase = fields.vortex_phase_field(z, q)
    F = [fields.memoized(fields.with_amplitude(phase, fields.random_log_amplitude(rng, c["escala"])))
         for _ in range(c["J"])]
    post = po.FiniteMixture(F)
    zq = sunflower(c["menu"])
    menu = [(p, float(np.angle(phase(np.array([p]))[0]))) for p in zq]
    J, w0 = c["J"], post.w
    G = tr.TransportGraph(0.05, 4)

    def build(lat, plist, both):
        lib = aq.PolicyLibrary(lat, K)
        M = np.array([f(lat.z) for f in F])
        for p in plist:
            fld = fields.Field(lambda x, p=p: sum(pi * f(x) for pi, f in zip(p, F)))
            for wt in ((tr.weight_finite(fld, K), tr.weight_limit(fld)) if both else (tr.weight_finite(fld, K),)):
                lib.solve(p @ M, paths=G.solve(wt, z, q).paths)
        return lib, M

    # --- referencia
    E = ev.PolarEvaluator(140, 400)
    FE = np.array([f(E.z) for f in F])
    fut = []
    for _ in range(14):                                # posteriores simuladas desde el prior
        zz, uu = menu[rng.integers(len(menu))]
        y = post.coefs(zz, uu)[rng.integers(J)] + c["sigma"] * rng.normal()
        fut.append(post.updated(zz, uu, y, c["sigma"]).w)
    ref, _ = build(lattice.build_lattice(c["h_ref"]), [*np.eye(J), w0, *fut], True)
    A = np.empty((len(ref.U), J))
    for l, u in enumerate(ref.U):
        A[l] = (FE * np.exp(-1j * ref.lat.interpolate(u, E.x, E.y))).real @ E.w
    Pbar = float(np.mean(np.abs(FE) @ E.w))
    val = aq.kg_library_mixture(A, post, menu, c["sigma"], c["paso_ref"])
    V0, Vor = float((A @ w0).max()), float(np.mean(A.max(0)))
    lb0 = 2 * np.pi * G.solve(tr.weight_finite(fields.Field(post.mean), K), z, q).value

    # --- adquisiciones (malla y cuadratura propias)
    lat = lattice.build_lattice(c["h_adq"])
    M = np.array([f(lat.z) for f in F])
    W = lat.weight / np.pi
    fan = [post.fantasies(*mq, c["sigma"], c["paso_adq"]) for mq in menu]
    acq, sec = {}, {}
    t = time.time()
    acq["kg_puntual"] = np.array([pr @ (np.abs(Q @ M) @ W) for Q, pr in fan]) - np.abs(w0 @ M) @ W
    sec["kg_puntual"] = time.time() - t
    coef = np.array([post.coefs(*mq) for mq in menu])
    acq["max_varianza"] = coef.var(1)
    acq["info_campo"] = np.array([pr @ np.sum(Q * np.log(np.maximum(Q, 1e-300) * J), 1) for Q, pr in fan])
    g = tr.TransportGraph(0.07, 3)
    for name, fin in (("transporte_limite", False), ("transporte_K", True)):
        t = time.time()
        px = aq.TransportProxy(lat, g, K, finite=fin)
        acq[name] = -np.array([pr @ [px.cost(p @ M) for p in Q] for Q, pr in fan])
        sec[name] = time.time() - t
    t = time.time()
    lib, _ = build(lat, [*np.eye(J), w0], False)
    acq["kg_biblioteca"] = aq.kg_library_mixture((lib.functionals() @ M.T).real, post, menu, c["sigma"], c["paso_adq"])
    sec["kg_biblioteca"] = time.time() - t
    best = float(val.max())
    pick = {k: int(np.argmax(v)) for k, v in acq.items() if k != "kg_puntual"}
    out = dict(seed=seed, n_mas=nplus, n_menos=nminus, P=Pbar, V0=V0, V_oraculo=Vor, mejor=best,
               valor={**{k: float(val[i]) for k, i in pick.items()}, "aleatoria": float(val.mean())},
               max_abs_kg_puntual=float(np.abs(acq["kg_puntual"]).max()), hueco_previo=1 - lb0 / (Pbar - V0),
               segundos=sec, correl={k: float(np.corrcoef(v, val)[0, 1]) for k, v in acq.items() if k != "kg_puntual"})
    # valor de transporte: ¿alguna ruta cambia entre hipótesis?
    out["rutas_distintas"] = len({tuple(G.solve(tr.weight_limit(f), z, q).pairs) for f in F})
    return out


def summary(rows):
    names = list(rows[0]["valor"])
    f = np.array([[(r["valor"][k] - r["V0"]) / (r["mejor"] - r["V0"]) for k in names] for r in rows])
    risk = np.array([[r["P"] - r["valor"][k] for k in names] for r in rows])
    boot = np.random.default_rng(0).integers(0, len(rows), (2000, len(rows)))
    print(f"familias={len(rows)}  |KG puntual| máx={max(r['max_abs_kg_puntual'] for r in rows):.1e}  "
          f"hueco política/cota previo med={np.median([r['hueco_previo'] for r in rows]):.3f}")
    print("método             fracción del valor alcanzable [IC95]   riesgo/riesgo(biblioteca)-1 [IC95]")
    b = names.index("kg_biblioteca")
    for i, k in enumerate(names):
        m = f[boot, i].mean(1)
        rr = risk[:, i].sum() / risk[:, b].sum() - 1
        rb = risk[boot, i].sum(1) / risk[boot, b].sum(1) - 1
        print(f"{k:18s} {f[:, i].mean():.3f} [{np.quantile(m, .025):.3f},{np.quantile(m, .975):.3f}]"
              f"        {rr:+.3f} [{np.quantile(rb, .025):+.3f},{np.quantile(rb, .975):+.3f}]")
    print("reducción de la pérdida: previa", round(float(np.mean([r['P'] - r['V0'] for r in rows])), 5),
          "mejor consulta", round(float(np.mean([r['P'] - r['mejor'] for r in rows])), 5),
          "oráculo", round(float(np.mean([r['P'] - r['V_oraculo'] for r in rows])), 5))
    print("segundos por decisión:", {k: round(float(np.median([r['segundos'][k] for r in rows])), 2) for k in rows[0]["segundos"]})


if __name__ == "__main__":
    base, n = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    rows = pmap(job, [(base, s) for s in range(n)])
    save(sys.argv[3] if len(sys.argv) > 3 else "e1_piloto", meta(base=base, n=n, **CFG), rows, t0)
    summary(rows)
