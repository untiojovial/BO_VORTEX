"""Figuras del manuscrito a partir de results/ y de dos cálculos rápidos. Escribe paper/fig*.pdf."""
import json
from pathlib import Path

import common  # noqa: F401  (rutas e hilos)
import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

R, OUT = common.ROOT / "results", common.ROOT / "paper"
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.family": "serif", "font.serif": ["DejaVu Serif"], "font.size": 8, "axes.edgecolor": "#bdbdbd", "axes.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.axisbelow": True, "axes.titlesize": 8.5, "axes.titlelocation": "left", "legend.frameon": False, "legend.fontsize": 7.5,
                     "lines.linewidth": 1.6, "pdf.fonttype": 42})
load = lambda n: json.loads((R / f"{n}.json").read_text())["filas"]
es = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))


def ci(d, q=(0.00625, 0.99375)):
    i = np.random.default_rng(12345).integers(0, len(d), (10_000, len(d)))
    return np.quantile(np.asarray(d)[i].mean(1), q)


def fig1():
    """Los dos mundos del ejemplo y la política de cada lado."""
    n = 401
    g = np.linspace(-1, 1, n)
    X, Y = np.meshgrid(g, g)
    ok = np.hypot(X, Y) <= 1
    fig, ax = plt.subplots(1, 2, figsize=(4.9, 2.55), layout="constrained")
    K, eta, b = 16, 0.99, 20
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be"])
    for a, s, t in ((ax[0], 1, "Mundo $s=+1$: corte a la izquierda"), (ax[1], -1, "Mundo $s=-1$: corte a la derecha")):
        A = np.where(ok, np.hypot(X, Y) * (1 + s * eta * np.tanh(b * X)), np.nan)
        im = a.imshow(A, extent=(-1, 1, -1, 1), origin="lower", cmap=cmap, vmin=0, vmax=2)
        a.plot([0, -s], [0, 0], color=ORANGE, lw=2.2, solid_capstyle="round")
        p = np.linspace(-0.87, 0.87, 8)
        PX, PY = np.meshgrid(p, p)
        m = (np.hypot(PX, PY) < 0.93)
        th = np.arctan2(PY[m], PX[m])
        a.quiver(PX[m], PY[m], np.cos(th), np.sin(th), color=INK, scale=17, width=0.007, headwidth=3.5, pivot="mid")
        a.plot(0, 0, "o", ms=5, color=INK, mec="white", mew=1)
        a.add_patch(plt.Circle((0, 0), 1, fill=False, color="#bdbdbd", lw=0.8))
        a.set(xticks=[], yticks=[], xlim=(-1.04, 1.04), ylim=(-1.04, 1.04), aspect="equal")
        a.set_title(t)
        a.grid(False)
        for sp in a.spines.values():
            sp.set_visible(False)
    c = fig.colorbar(im, ax=ax, shrink=0.8, aspect=18, ticks=[0, 1, 2])
    c.outline.set_visible(False)
    c.set_label("amplitud $|F_s|$")
    fig.savefig(OUT / "fig1_ejemplo.pdf")


def fig2():
    """Teoremas A y B frente a la mejor política."""
    T = load("teorema")
    Ks = sorted({r["K"] for r in T})
    fig, ax = plt.subplots(figsize=(3.3, 2.3), layout="constrained")
    for k, col, t, mk in (("KC_sup", BLUE, "mejor política encontrada", "o"), ("KC_inf", ORANGE, "cota inferior (Teorema A)", "s")):
        v = np.array([[r[k] / r["dosPiT"] for r in T if r["K"] == K] for K in Ks])
        ax.fill_between(Ks, v.min(1), v.max(1), color=col, alpha=0.12, lw=0)
        ax.plot(Ks, np.median(v, 1), color=col, marker=mk, ms=5.5, mec="white", mew=1, label=t)
    ax.axhline(1, color=INK2, lw=1.1, ls=(0, (6, 4)))
    ax.text(8, 1.012, "límite del Teorema B: 1", color=INK2, fontsize=7.5, va="bottom")
    ax.set(xscale="log", xticks=Ks, xticklabels=Ks, ylim=(0.4, 1.08), xlabel="pendiente máxima $K$", ylabel=r"$K\,C_K\,/\,2\pi T$")
    ax.minorticks_off()
    ax.yaxis.set_major_formatter(es)
    ax.legend(loc="lower right")
    fig.savefig(OUT / "fig2_teoremas.pdf")


def fig3():
    """Régimen: fracción del valor alcanzable según la incertidumbre de fase (exploratorio, K = 16)."""
    E = load("e4_regimen")
    taus = sorted({r["tau"] for r in E})
    deg = [r"0", "5", "10", "19", "39"]
    fig, ax = plt.subplots(figsize=(3.3, 2.3), layout="constrained")
    for k, col, t, mk in (("kg_biblioteca", BLUE, "acoplada", "o"), ("info_campo", AQUA, "información del campo", "^"), ("kg_puntual", ORANGE, "ganancia puntual", "s")):
        v = np.array([[(r["valor"][k] - r["V0"]) / (r["mejor"] - r["V0"]) for r in E if r["tau"] == x] for x in taus])
        ax.plot(range(len(taus)), v.mean(1), color=col, marker=mk, ms=5.5, mec="white", mew=1, label=t)
    ax.set(xticks=range(len(taus)), xticklabels=deg, ylim=(0, 1.05), xlabel="incertidumbre de fase (grados)", ylabel="fracción del valor alcanzable")
    ax.yaxis.set_major_formatter(es)
    ax.legend(loc="lower right")
    fig.savefig(OUT / "fig3_regimen.pdf")


def fig4():
    """Turbulencia: diferencias por Rytov y ley de pérdida."""
    C = load("e6_confirmacion")
    S = sorted({r["seed"] for r in C})
    RY = [0.3, 0.6, 1.0]
    fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.6), layout="constrained")
    a = ax[0]
    pares = [("lspv32_envolvente", BLUE, "o", "cortes de transporte, sin ascenso"), ("mc_ponderado+ascenso", ORANGE, "s", "mínimos cuadrados + ascenso"),
             ("flujo_amplitud+ascenso", AQUA, "^", "cortes de transporte + ascenso")]
    for j, (k, col, mk, t) in enumerate(pares):
        k = "flujo_K" if j == 0 else k
        for i, ry in enumerate(RY):
            d = [np.mean([100 * (r["eta"][k] - r["eta"]["lspv32_envolvente"]) for r in C if r["seed"] == s and r["rytov"] == ry]) for s in S]
            lo, hi = ci(d)
            x = i + (j - 1) * 0.2
            a.plot([x, x], [lo, hi], color=col, lw=1.6, solid_capstyle="round")
            a.plot(x, np.mean(d), mk, color=col, ms=6, mec="white", mew=1, label=t if i == 0 else None)
    a.axhline(0, color=INK2, lw=1.1, ls=(0, (6, 4)))
    a.text(2.45, -0.12, "mejor corte LSPV: 0", ha="right", va="top", color=INK2, fontsize=7.5)
    a.set(xticks=range(3), xticklabels=["0,3", "0,6", "1,0"], xlim=(-0.45, 2.5), ylim=(-1, 8.6), xlabel="intensidad de la turbulencia (Rytov)", ylabel="puntos de rendimiento ganados")
    a.grid(axis="x", visible=False)
    a.set_title("a. Ventaja sobre la familia LSPV")
    a.legend(loc="upper left")
    a = ax[1]
    for k, col, mk, t, (m, b) in ((6, BLUE, "o", "paso 0,90 $r_0$", (0.23272, 0.07093)), (3, ORANGE, "s", "paso 0,45 $r_0$", (0.13459, 0.03435))):
        r = [x for x in C if x["bin"] == k and x["snr"] is None]
        x = np.array([q["T"] for q in r])
        a.plot(x, [1 - np.sqrt(q["eta"]["cota_verdad"]) for q in r], mk, color=col, ms=3.2, alpha=0.55, mec="none", label=t)
        u = np.array([0, x.max() * 1.03])
        a.plot(u, m * u + b, color=col, lw=1.6)
    a.set(xlabel="coste de corte $T$ (radio de pupila = 1)", ylabel="pérdida de amplitud", ylim=(0, None), xlim=(0, None))
    a.xaxis.set_major_formatter(es)
    a.yaxis.set_major_formatter(es)
    a.set_title("b. Recta fijada en el piloto, campos nuevos")
    a.legend(loc="upper left", handletextpad=0.2, markerscale=1.8)
    fig.savefig(OUT / "fig4_turbulencia.pdf")


if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4):
        f()
