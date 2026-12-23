"""Recalcula desde results/ las cifras de los manuscritos y comprueba que cada una aparece en el texto.

Comprueba presencia, no contexto: no sustituye a leer la frase. Uso: verifica_manuscrito.py [archivo.tex ...]
"""
import contextlib
import io
import json
import re
import sys

import common
import numpy as np

from bovortex import analytic

R = common.ROOT / "results"
load = lambda n: json.loads((R / f"{n}.json").read_text())["filas"]
CIFRAS = []


def add(name, value, dec, floor=False, sign=False):
    v = float(value)
    v = np.floor(v * 10**dec) / 10**dec if floor else v
    CIFRAS.append((name, float(value), f"{abs(v):.{dec}f}", ("-" if v < 0 else "+") if sign else ""))


def by_seed(rows, f):
    return np.array([np.mean([f(r) for r in rows if r["seed"] == s]) for s in sorted({r["seed"] for r in rows})])


def boot(stat, n, q=0.0125):
    i = np.random.default_rng(12345).integers(0, n, (10_000, n))
    return np.quantile([stat(k) for k in i], [q / 2, 1 - q / 2])


def interval(name, d, dec, scale=1):
    d = np.asarray(d) * scale
    add(name, d.mean(), dec, sign=True)
    for t, c in zip(("inf", "sup"), boot(lambda i: d[i].mean(), len(d))):
        add(f"{name} {t}", c, dec, sign=True)


def frac(rows, k):
    return np.mean([(r["valor"][k] - r["V0"]) / (r["mejor"] - r["V0"]) for r in rows])


# ejemplo
add("B_K", analytic.lower_bound_no_data(16), 5)
add("A_K", analytic.upper_bound_one_query(), 5)
for e in (0, 0.001, 0.01):
    add(f"reducción garantizada eps={e}", 100 * analytic.guaranteed_reduction(eps=e), 1, floor=True)
# teoremas
T = load("teorema")
for K, d in ((8, 0), (64, 1)):
    add(f"hueco mediano K={K}", 100 * np.median([1 - r["KC_inf"] / r["KC_sup"] for r in T if r["K"] == K]), d)
# H1-H4
e1 = load("e1_confirmacion")
risk = {k: np.array([r["P"] - r["valor"][k] for r in e1]) for k in e1[0]["valor"]}
b = risk["kg_biblioteca"]
for h, k, d in (("H1", "transporte_K", 2), ("H2", "info_campo", 1)):
    f = lambda i: 100 * (risk[k][i] - b[i]).mean() / b[i].mean()
    add(h, f(np.arange(len(e1))), d, sign=True)
    for t, c in zip(("inf", "sup"), boot(f, len(e1))):
        add(f"{h} {t}", c, d, sign=True)
for k in ("kg_biblioteca", "transporte_K", "info_campo", "max_varianza", "aleatoria"):
    add(f"E1 fracción {k}", 100 * frac(e1, k), 1)
x = 100 * np.array([r["valor"]["kg_puntual"] / r["mejor"] for r in load("e2a_confirmacion")])
add("H3", x.mean(), 1)
for t, c in zip(("inf", "sup"), boot(lambda i: x[i].mean(), len(x))):
    add(f"H3 {t}", c, 1)
interval("H4", by_seed(load("e2b_confirmacion"), lambda r: r["valor"]["kg_biblioteca"] - r["valor"]["kg_puntual"]), 3)
# régimen, memoria, armónico
E4 = load("e4_regimen")
for tau in (0.0, 0.1, 0.2):
    add(f"régimen K=16 tau={tau}", 100 * frac([r for r in E4 if r["tau"] == tau], "kg_puntual"), 0)
e3 = load("e3_confirmacion")
add("sin memoria", np.mean([h["sin_memoria"] for h in e3["control"]]), 4)
add("con memoria", np.mean([h["con_memoria"] for h in e3["control"]]), 4)
r2 = [np.median([h["r2"] for h in e3["armonico"] if h["soft"] == s]) for s in (0.1, 0.3, 1.0)]
add("R2 armónico mín.", 100 * min(r2), 0)
add("R2 armónico máx.", 100 * max(r2), 0)
# H5-H8
mean = lambda r, k, hw: float(np.mean(np.array(r["valor"][k])[:, hw]))
interval("H5", by_seed(load("e5o_confirmacion"), lambda r: (mean(r, "kg_biblioteca", 0) - mean(r, "kg_puntual", 0)) / r["oraculo"][0]), 1, 100)
interval("H6", by_seed([r for r in load("e5t_confirmacion") if r["tau"] == 0.2], lambda r: (r["valor"]["kg_biblioteca"] - r["valor"]["kg_puntual"]) / r["P"]), 2, 100)
C = [r for r in load("e5c_confirmacion") if r["grados"] == 10]
h = lambda a, c: by_seed(C, lambda r: np.mean([mean(r, a, w) - mean(r, c, w) for w in (0, 1)]))
interval("H7", h("kg_biblioteca", "kg_puntual"), 2, 100)
interval("H8", h("kg_biblioteca", "rejilla_doble"), 2, 100)
add("puntual - barrido", 100 * h("kg_puntual", "rejilla_doble").mean(), 2)
# H9-H12
E6 = load("e6_confirmacion")
dif = lambda a, c, f=lambda r: True: by_seed([r for r in E6 if f(r)], lambda r: r["eta"][a] - r["eta"][c])
interval("H9", dif("flujo_K", "lspv32_envolvente"), 2, 100)
interval("H10", dif("flujo_amplitud+ascenso", "mc_ponderado+ascenso"), 2, 100)
interval("H11", dif("flujo_K", "flujo_irradiancia"), 2, 100)
interval("ascenso - flujo_K", dif("mc_ponderado+ascenso", "flujo_K"), 2, 100)
add("flujo irradiancia - envolvente", 100 * dif("flujo_irradiancia", "lspv32_envolvente").mean(), 2)
for ry in (0.3, 1.0):
    add(f"H9 Rytov {ry}", 100 * dif("flujo_K", "lspv32_envolvente", lambda r: r["rytov"] == ry).mean(), 2)
LEY = {6: (0.23272, 0.07093), 3: (0.13459, 0.03435)}


def law(rows, k, d="T", ab=None):
    r = [q for q in rows if q["bin"] == k and q["snr"] is None]
    y, t = np.array([1 - np.sqrt(q["eta"]["cota_verdad"]) for q in r]), np.array([q[d] for q in r], float)
    a, c = ab or LEY[k]
    return y, a * t + c


for k in (6, 3):
    y, p = law(E6, k)
    add(f"H12 R2 bin {k}", 1 - np.mean((y - p) ** 2) / y.var(), 3)
    y, p = law(load("e6_sens_Dr0_12"), k)
    add(f"H12 R2 D/r0=12 bin {k}", 1 - np.mean((y - p) ** 2) / y.var(), 2)
    pil = [q for q in load("e6_piloto") if q["bin"] == k and q["snr"] is None]
    ab = np.polyfit([q["cargas"] for q in pil], [1 - np.sqrt(q["eta"]["cota_verdad"]) for q in pil], 1)
    y, p = law(E6, k, "cargas", tuple(ab))
    add(f"recuento R2 bin {k}", 1 - np.mean((y - p) ** 2) / y.var(), 2)
# H13-H15
if (R / "e7_confirmacion.json").exists():
    from ajuste_ley import FORMAS, design, within
    from confirmacion_ley import LEYES
    L = [r for r in load("e7_confirmacion") if r["paso_r0"] <= 1.5]
    y, s = np.array([r["perdida"] for r in L]), np.array([r["seed"] for r in L])
    p = {d: FORMAS[f][1](design(L, d) @ np.array(c)) for d, (f, c) in LEYES.items()}
    m = {d: np.array([np.mean((y - p[d])[s == q] ** 2) for q in np.unique(s)]) for d in p}
    n = len(np.unique(s))
    add("H13", np.sqrt(m["T"].mean()), 4)
    for t, c in zip(("inf", "sup"), boot(lambda i: np.sqrt(m["T"][i].mean()), n, 1 / 60)):
        add(f"H13 {t}", c, 4)
    for hh, d in (("H14", "raiz_N"), ("H15", "T1")):
        g = lambda i: np.sqrt(m[d][i].mean()) - np.sqrt(m["T"][i].mean())
        add(hh, g(np.arange(n)), 4, sign=True)
        for t, c in zip(("inf", "sup"), boot(g, n, 1 / 60)):
            add(f"{hh} {t}", c, 4, sign=True)
    for d in p:
        if d == "T":
            add("% explicado dentro de celda, T", 100 * within(L, y, p[d]), 0)
    add("RMSE recuento", np.sqrt(m["raiz_N"].mean()), 4)
    with contextlib.redirect_stdout(io.StringIO()):
        import rival_recuento as rr
    add("RMSE recuento libre", np.sqrt(rr.Nq.mean()), 4)

if __name__ == "__main__":
    files = [common.ROOT / "paper" / f for f in (sys.argv[1:] or ["manuscrito.tex"])]
    bad = 0
    for f in files:
        t = f.read_text().replace("{,}", ",").replace("−", "-")
        t = re.sub(r"(?<=\d),(?=\d)", ".", t) if "spanish" in t else t
        miss = [(n, v, sg + s) for n, v, s, sg in CIFRAS if not re.search(r"(?<![\d.])" + (re.escape(sg) if sg == "-" else "") + re.escape(s) + r"(?!\d|\.\d)", t)]
        print(f"{f.name}: {len(CIFRAS) - len(miss)} de {len(CIFRAS)} cifras encontradas")
        for n, v, s in miss:
            print(f"   falta  {n}: {v:.6g} -> {s}")
        bad += len(miss)
    sys.exit(bad > 0)
