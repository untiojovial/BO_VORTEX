"""E6. Decidir la superficie de un espejo continuo con turbulencia de Kolmogorov y centelleo.

El campo se propaga por óptica ondulatoria; la cámara mide el campo complejo promediado por píxel, con ruido.
Rendimiento: |∫F e^{-iu}|^2 / (∫|F|)^2 sobre el campo fino verdadero (1 = conjugación de fase perfecta).
Uso: e6.py <semilla_base> <n> <nombre> [N L píxeles [D/r0]]
"""
import sys
import time

from common import meta, pmap, save

import numpy as np

from bovortex import reconstruct as rc, turbulence as tb

C6 = dict(D_r0=8, N=512, L=4.8, rytov=[0.3, 0.6, 1.0], bin=[6, 3], snr=[None, 4], px_por_paso=4, acoplamiento=0.15, iter=20)
_t = {}


def optics(k):
    if k not in _t:
        dx = C6["L"] / C6["N"]
        cam, M = rc.Camera(k * dx), rc.Facesheet(k * dx * C6["px_por_paso"], C6["acoplamiento"])
        x = (np.arange(C6["N"]) - C6["N"] // 2) * dx
        X, Y = np.meshgrid(x + dx / 2, x + dx / 2, indexing="ij")
        ok = np.hypot(X, Y) < 1
        _t[k] = cam, M, M.basis(cam.z), ok, M.basis((X + 1j * Y)[ok])
    return _t[k]


def envelope(cam, A, F, nh):
    """Mejor desplazamiento de LSPV+h según el rendimiento medido en el espejo.

    Ninguna regla de selección entre esos desplazamientos puede dar más rendimiento medido.
    """
    a, ls = np.abs(F), rc.least_squares(cam, F)
    h = rc.TAU * np.arange(nh) / nh
    P = ls[:, None] + rc.wrap((np.angle(F) - ls)[:, None] - h) + h
    c = rc.fit(A, P, a)
    e = np.abs(F @ np.exp(-1j * (A @ c)))
    return c[:, np.argmax(e)]


def surfaces(cam, A, F, pitch, it):
    """Órdenes por método y segundos de cada uno."""
    a, one, out, sec = np.abs(F), np.ones(cam.n), {}, {}

    def run(name, f):
        t = time.perf_counter()
        out[name] = f()
        sec[name] = time.perf_counter() - t
    run("mc", lambda: rc.fit(A, rc.least_squares(cam, F), one))
    run("mc_ponderado", lambda: rc.fit(A, rc.least_squares(cam, F, a**2), a))
    for n in (1, 7):
        run(f"lspv{n}", lambda: rc.fit(A, rc.lspv(cam, F, n), one))
    run("lspv7_ajuste_ponderado", lambda: rc.fit(A, rc.lspv(cam, F, 7), a))
    run("lspv32_envolvente", lambda: envelope(cam, A, F, 32))
    run("flujo_irradiancia", lambda: rc.fit(A, rc.min_cost_flow_phase(cam, F, a**2), a))
    run("flujo_amplitud", lambda: rc.fit(A, rc.min_cost_flow_phase(cam, F, a), a))
    K = 2 * np.pi / pitch
    run("flujo_K", lambda: rc.fit(A, rc.min_cost_flow_phase(cam, F, a / (K + rc.phase_speed(cam, F))), a))
    for s in ("mc_ponderado", "lspv32_envolvente", "flujo_amplitud"):
        run(f"{s}+ascenso", lambda: rc.ascend(A, F, out[s], it))
    run("optimo_local", lambda: rc.optimise(A, F, [out[s] for s in ("mc_ponderado+ascenso", "lspv32_envolvente+ascenso", "flujo_amplitud+ascenso")]))
    return out, sec


def job(a):
    base, seed, ry = a
    x, U = tb.pupil_field(np.random.default_rng([base, seed]), ry, C6["D_r0"], C6["N"], C6["L"])
    rows = []
    for k in C6["bin"]:
        cam, M, A, ok, AE = optics(k)
        FE, F0 = U[ok], cam.sample(x, U)
        q = int(np.abs(np.rint(cam.Curl @ rc.wrap(cam.D @ np.angle(F0)) / rc.TAU))[:-1].sum())
        for snr in C6["snr"]:
            rng = np.random.default_rng([base, seed, 9])
            s = 0 if snr is None else np.sqrt(np.mean(np.abs(F0) ** 2) / 2) / snr
            F = F0 + s * (rng.normal(size=cam.n) + 1j * rng.normal(size=cam.n))
            c, sec = surfaces(cam, A, F, M.pitch, C6["iter"])
            e = {n: rc.efficiency(FE, AE @ v) for n, v in c.items()}
            e["cota_verdad"] = rc.efficiency(FE, AE @ rc.optimise(AE, FE, [c["optimo_local"]], 60)) if snr is None else None
            d = cam.D @ rc.min_cost_flow_phase(cam, F0, np.abs(F0))
            T = float(cam.edge(np.abs(F0)) @ np.abs(np.rint((d - rc.wrap(d)) / rc.TAU)) * cam.px / (np.abs(F0).sum() * cam.px**2))
            rows.append(dict(T=T, seed=seed, rytov=ry, bin=k, snr=snr, cargas=q, eta=e, segundos=sec,
                             pasos_r0=M.pitch * C6["D_r0"] / 2, var_logamp=float(np.log(np.abs(FE)).var())))
    return rows


def summary(rows):
    for ry in C6["rytov"]:
        for k in C6["bin"]:
            for snr in C6["snr"]:
                r = [x for x in rows if (x["rytov"], x["bin"], x["snr"]) == (ry, k, snr)]
                e = {n: 100 * np.mean([x["eta"][n] for x in r]) for n in r[0]["eta"] if r[0]["eta"][n] is not None}
                print(f"Rytov {ry} paso/r0={r[0]['pasos_r0']:.2f} SNR={snr} cargas={np.mean([x['cargas'] for x in r]):.0f} | "
                      + "  ".join(f"{n} {v:.1f}" for n, v in e.items()))
    print("ms:", {n: round(1e3 * float(np.median([x["segundos"][n] for x in rows if x["bin"] == C6["bin"][-1]])), 1) for n in rows[0]["segundos"]})


if __name__ == "__main__":
    base, n, name = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    if len(sys.argv) > 4:                                       # sensibilidad: N, L y píxel de cámara en puntos de malla
        C6.update(N=int(sys.argv[4]), L=float(sys.argv[5]), bin=[int(k) for k in sys.argv[6].split(",")], rytov=[0.3, 0.6])
    if len(sys.argv) > 7:
        C6["D_r0"] = float(sys.argv[7])
    t0 = time.time()
    rows = [r for b in pmap(job, [(base, s, ry) for s in range(n) for ry in C6["rytov"]]) for r in b]
    save(name, meta(base=base, n=n, **C6), rows, t0)
    summary(rows)
