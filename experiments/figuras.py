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
SUF = ""
es = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", t(",", ".")).replace("-", "−"))


def t(a, b):
    """Texto en español o en inglés según la versión que se dibuja."""
    return b if SUF else a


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
    for a, s, n_ in ((ax[0], 1, t("Mundo $s=+1$: corte a la izquierda", "World $s=+1$: cut on the left")), (ax[1], -1, t("Mundo $s=-1$: corte a la derecha", "World $s=-1$: cut on the right"))):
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
        a.set_title(n_)
        a.grid(False)
        for sp in a.spines.values():
            sp.set_visible(False)
    c = fig.colorbar(im, ax=ax, shrink=0.8, aspect=18, ticks=[0, 1, 2])
    c.outline.set_visible(False)
    c.set_label(t("amplitud $|F_s|$", "amplitude $|F_s|$"))
    fig.savefig(OUT / f"fig1_ejemplo{SUF}.pdf")


def fig2():
    """Teoremas A y B frente a la mejor política."""
    T = load("teorema")
    Ks = sorted({r["K"] for r in T})
    fig, ax = plt.subplots(figsize=(3.3, 2.3), layout="constrained")
    for k, col, n_, mk in (("KC_sup", BLUE, t("mejor política encontrada", "best policy found"), "o"), ("KC_inf", ORANGE, t("cota inferior (Teorema A)", "lower bound (Theorem A)"), "s")):
        v = np.array([[r[k] / r["dosPiT"] for r in T if r["K"] == K] for K in Ks])
        ax.fill_between(Ks, v.min(1), v.max(1), color=col, alpha=0.12, lw=0)
        ax.plot(Ks, np.median(v, 1), color=col, marker=mk, ms=5.5, mec="white", mew=1, label=n_)
    ax.axhline(1, color=INK2, lw=1.1, ls=(0, (6, 4)))
    ax.text(8, 1.012, t("límite del Teorema B: 1", "limit in Theorem B: 1"), color=INK2, fontsize=7.5, va="bottom")
    ax.set(xscale="log", xticks=Ks, xticklabels=Ks, ylim=(0.3, 1.08), xlabel=t("pendiente máxima $K$", "maximal slope $K$"), ylabel=r"$K\,C_K\,/\,2\pi T$")
    ax.minorticks_off()
    ax.yaxis.set_major_formatter(es)
    ax.legend(loc="lower right")
    fig.savefig(OUT / f"fig2_teoremas{SUF}.pdf")


def fig3():
    """Régimen: fracción del valor alcanzable según la incertidumbre de fase (exploratorio, K = 16)."""
    E = load("e4_regimen")
    taus = sorted({r["tau"] for r in E})
    deg = [r"0", "5", "10", "19", "39"]
    fig, ax = plt.subplots(figsize=(3.3, 2.3), layout="constrained")
    for k, col, n_, mk in (("kg_biblioteca", BLUE, t("acoplada", "coupled"), "o"), ("info_campo", AQUA, t("información del campo", "field information"), "^"), ("kg_puntual", ORANGE, t("ganancia puntual", "pointwise gain"), "s")):
        v = np.array([[(r["valor"][k] - r["V0"]) / (r["mejor"] - r["V0"]) for r in E if r["tau"] == x] for x in taus])
        ax.plot(range(len(taus)), v.mean(1), color=col, marker=mk, ms=5.5, mec="white", mew=1, label=n_)
    ax.set(xticks=range(len(taus)), xticklabels=deg, ylim=(0, 1.05), xlabel=t("incertidumbre de fase (grados)", "phase uncertainty (degrees)"), ylabel=t("fracción del valor alcanzable", "fraction of attainable value"))
    ax.yaxis.set_major_formatter(es)
    ax.legend(loc="lower right")
    fig.savefig(OUT / f"fig3_regimen{SUF}.pdf")


def fig4():
    """Turbulencia: diferencias con la envolvente LSPV por Rytov."""
    C = load("e6_confirmacion")
    S = sorted({r["seed"] for r in C})
    RY = [0.3, 0.6, 1.0]
    fig, a = plt.subplots(figsize=(3.7, 2.6), layout="constrained")
    pares = [("flujo_K", BLUE, "o", t("cortes de transporte, sin ascenso", "transport cuts, no ascent")), ("mc_ponderado+ascenso", ORANGE, "s", t("mínimos cuadrados + ascenso", "least squares + ascent")),
             ("flujo_amplitud+ascenso", AQUA, "^", t("cortes de transporte + ascenso", "transport cuts + ascent"))]
    for j, (k, col, mk, n) in enumerate(pares):
        for i, ry in enumerate(RY):
            d = [np.mean([100 * (r["eta"][k] - r["eta"]["lspv32_envolvente"]) for r in C if r["seed"] == s and r["rytov"] == ry]) for s in S]
            lo, hi = ci(d)
            x = i + (j - 1) * 0.2
            a.plot([x, x], [lo, hi], color=col, lw=1.6, solid_capstyle="round")
            a.plot(x, np.mean(d), mk, color=col, ms=5, mew=0, label=n if i == 0 else None)
    a.axhline(0, color=INK2, lw=1.1, ls=(0, (6, 4)))
    a.text(2.45, -0.12, t("mejor corte LSPV: 0", "best LSPV cut: 0"), ha="right", va="top", color=INK2, fontsize=7.5)
    a.set(xticks=range(3), xticklabels=t(["0,3", "0,6", "1,0"], ["0.3", "0.6", "1.0"]), xlim=(-0.45, 2.5), ylim=(-1, 9.6),
          xlabel=t("intensidad de la turbulencia (Rytov)", "turbulence strength (Rytov)"), ylabel=t("puntos de rendimiento ganados", "efficiency points gained"))
    a.grid(axis="x", visible=False)
    a.legend(loc="upper left")
    fig.savefig(OUT / f"fig4_turbulencia{SUF}.pdf")


def fig5():
    """Leyes congeladas en configuraciones nuevas."""
    from ajuste_ley import FORMAS, design
    from confirmacion_ley import LEYES
    L = [r for r in load("e7_confirmacion") if r["paso_r0"] <= 1.5]
    y = np.array([r["perdida"] for r in L])
    D = np.array([r["D_r0"] for r in L])
    fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.5), layout="constrained", sharex=True, sharey=True)
    tit = {"T": t("a. Longitud con peso ($T$)", "a. Weighted length ($T$)"), "T1": t("b. Longitud sin peso", "b. Unweighted length"), "raiz_N": t("c. Número de defectos", "c. Number of defects")}
    for a, d in zip(ax, ("T", "T1", "raiz_N")):
        f, c = LEYES[d]
        p = FORMAS[f][1](design(L, d) @ np.array(c))
        a.plot([0, 0.42], [0, 0.42], color=INK2, lw=1.1, ls=(0, (6, 4)))
        for v, col, mk in ((5, BLUE, "o"), (10, ORANGE, "s"), (16, AQUA, "^")):
            a.plot(p[D == v], y[D == v], mk, color=col, ms=3.2, alpha=0.6, mec="none", label=f"$D/r_0={v}$")
        a.set_title(tit[d])
        a.text(0.97, 0.05, "RMSE " + f"{np.sqrt(np.mean((y - p) ** 2)):.4f}".replace(".", t(",", ".")), transform=a.transAxes, ha="right", color=INK2, fontsize=7.5)
        a.set(xlim=(0, 0.42), ylim=(0, 0.42), aspect="equal", xticks=[0, 0.1, 0.2, 0.3, 0.4], yticks=[0, 0.1, 0.2, 0.3, 0.4])
        a.xaxis.set_major_formatter(es)
        a.yaxis.set_major_formatter(es)
    ax[1].set_xlabel(t("pérdida predicha", "predicted loss"))
    ax[0].set_ylabel(t("pérdida medida", "measured loss"))
    ax[0].legend(loc="upper left", handletextpad=0.1, markerscale=1.8)
    fig.savefig(OUT / f"fig5_ley{SUF}.pdf")


if __name__ == "__main__":
    for SUF in ("", "_en"):
        for f in (fig1, fig2, fig3, fig4, fig5):
            f()
