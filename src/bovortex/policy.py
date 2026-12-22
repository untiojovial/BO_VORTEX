"""Recomendación terminal: max_u int rho Re(m e^{-iu}) con |grad u| <= K.

Tres piezas:
* ``mincut_policy``: óptimo global del problema discreto (etiquetas) por corte
  mínimo de Ishikawa; las restricciones |u_i-u_j| <= K|x_i-x_j| son convexas en la
  diferencia, así que la no convexidad del objetivo no importa.
* ``cut_policy``: fase ramificada fuera de los cortes del transporte y extensión de
  McShane (la construcción de la cota superior).
* ``polish``: ascenso monótono P1 (mayorización + ADMM) con la restricción de norma
  del gradiente en cada triángulo. Siempre devuelve una política admisible.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from ortools.graph.python import max_flow
from scipy.sparse.csgraph import breadth_first_order, minimum_spanning_tree
from scipy.sparse.linalg import splu

from .lattice import Lattice


def _wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


@dataclass
class Policy:
    lat: Lattice
    u: np.ndarray
    K: float

    def __call__(self, x, y):
        return self.lat.interpolate(self.u, x, y)

    @property
    def max_gradient(self):
        return float(self.lat.grad_norm(self.u).max())


def nodal_value(lat, m, u, rho=1 / np.pi):
    """Recompensa con cuadratura nodal (la que ve el optimizador)."""
    return float(np.sum(lat.weight * rho * (m * np.exp(-1j * u)).real))


def nodal_cost(lat, m, u, rho=1 / np.pi):
    return float(np.sum(lat.weight * rho * (np.abs(m) - (m * np.exp(-1j * u)).real)))


# ---------------------------------------------------------------- corte mínimo
_OFF = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2), (2, -1), (1, -2)]


def mincut_policy(lat: Lattice, m, K, p=5, span=4 * np.pi, rho=1 / np.pi, relax=False):
    """Óptimo global sobre etiquetas múltiplos de K h/p.

    ``relax=False`` redondea las cotas hacia abajo; ``relax=True`` hacia arriba.
    Devuelve (u, coste nodal). Con p=5 las direcciones (1,1) y (2,1) casi son exactas.
    """
    step = K * lat.h / p
    L = int(np.ceil(span / step)) + 1
    lab = np.arange(L) * step - span / 2
    n = lat.n
    a = lat.weight * rho
    cost = a[:, None] * (np.abs(m)[:, None] - (m[:, None] * np.exp(-1j * lab)).real)
    d = np.diff(cost, axis=1)                      # (n, L-1)
    V = L - 1
    scale = 1e10 / max(float(a.sum() * np.abs(m).max()), 1e-300)
    di_ = np.rint(d * scale).astype(np.int64)
    big = int(np.abs(di_).sum()) + 1
    ids = np.arange(n * V).reshape(n, V)
    s_, t_ = n * V, n * V + 1
    # x=1 (u_i > etiqueta l) es el lado sumidero; la implicación a=>b es el arco b->a infinito
    src = [np.full(n * V, s_), ids.ravel(), ids[:, :-1].ravel()]
    dst = [ids.ravel(), np.full(n * V, t_), ids[:, 1:].ravel()]
    cap = [np.maximum(di_, 0).ravel(), np.maximum(-di_, 0).ravel(), np.full(n * (V - 1), big)]
    I = lat.index
    N = I.shape[0]
    ii, jj = np.nonzero(I >= 0)
    rnd = np.ceil if relax else np.floor
    for di, dj in _OFF:
        a_, b_ = ii + di, jj + dj
        ok = (a_ >= 0) & (a_ < N) & (b_ >= 0) & (b_ < N)
        q = np.full(ii.size, -1)
        q[ok] = I[a_[ok], b_[ok]]
        s = np.nonzero(q >= 0)[0]
        t = q[s]
        k = int(rnd(p * np.hypot(di, dj) + (-1e-9 if relax else 1e-9)))
        if k >= V:
            continue
        for u_, v_ in ((s, t), (t, s)):           # u_u - u_v <= k
            src.append(ids[v_, :V - k].ravel())
            dst.append(ids[u_, k:].ravel())
            cap.append(np.full(src[-1].size, big))
    g = max_flow.SimpleMaxFlow()
    g.add_arcs_with_capacity(np.concatenate(src), np.concatenate(dst), np.concatenate(cap))
    if g.solve(s_, t_) != g.OPTIMAL:
        raise RuntimeError("flujo máximo no resuelto")
    x = np.ones(n * V + 2, bool)
    x[np.asarray(g.get_source_side_min_cut())] = False
    lev = x[:n * V].reshape(n, V).sum(1)
    return lab[lev], float(cost[np.arange(n), lev].sum())


# ---------------------------------------------------------------- cortes + McShane
def _crosses(p, q, a, b):
    """Matriz booleana: el segmento p-q corta al segmento a-b."""
    def orient(u, v, w):
        return ((v - u).conjugate() * (w - u)).imag
    p, q = p[:, None], q[:, None]
    a, b = a[None], b[None]
    return (orient(a, b, p) * orient(a, b, q) < 0) & (orient(p, q, a) * orient(p, q, b) < 0)


def branch_phase(lat: Lattice, m, paths):
    """Rama real de arg m en la retícula, sin cruzar los cortes."""
    I = lat.index
    e = [(I[:-1, :].ravel(), I[1:, :].ravel()), (I[:, :-1].ravel(), I[:, 1:].ravel())]
    i = np.concatenate([a for a, _ in e])
    j = np.concatenate([b for _, b in e])
    ok = (i >= 0) & (j >= 0)
    i, j = i[ok], j[ok]
    z = lat.z + 1e-7 * (0.31 + 0.77j)              # posición general
    cut = np.zeros(i.size, bool)
    for P in paths:
        P = np.append(P, P[-1] * 1.5) if abs(abs(P[-1]) - 1) < 1e-9 else P
        cut |= _crosses(z[i], z[j], P[:-1], P[1:]).any(1)
    th = np.angle(m)
    out = np.full(lat.n, np.nan)
    # el árbol evita saltos ambiguos (nodos junto a un cero) y nunca cruza un corte si puede
    cost = np.where(cut, 1e6, 0.01 + np.abs(_wrap(th[i] - th[j])))
    G = sp.csr_matrix((cost, (i, j)), (lat.n, lat.n))
    M = minimum_spanning_tree(G)
    order, pred = breadth_first_order(M, int(np.argmax(np.abs(m))), directed=False)
    out[order[0]] = th[order[0]]
    for k in order[1:]:
        out[k] = out[pred[k]] + _wrap(th[k] - th[pred[k]])
    return out


def _dist_to_paths(z, paths):
    d = np.full(z.size, np.inf)
    for P in paths:
        a, b = P[:-1][None], P[1:][None]
        ab = b - a
        L2 = np.maximum(np.abs(ab) ** 2, 1e-300)
        t = np.clip((ab.conjugate() * (z[:, None] - a)).real / L2, 0, 1)
        d = np.minimum(d, np.abs(z[:, None] - a - t * ab).min(1))
    return d


def cut_policy(lat: Lattice, m, K, paths, eps=0.05):
    th = branch_phase(lat, m, paths)
    if not paths:
        S = np.ones(lat.n, bool)
    else:
        S = _dist_to_paths(lat.z, paths) >= (1 + eps) * np.pi / K
    if not S.any():
        return np.full(lat.n, th.mean())
    # McShane solo dentro del tubo y por bloques; el refinado garantiza la cota global
    u, zs, ts = th.copy(), lat.z[S], th[S]
    out = np.nonzero(~S)[0]
    for blk in np.array_split(out, max(1, out.size * zs.size // 4_000_000)):
        D = K * np.abs(lat.z[blk][:, None] - zs[None])
        u[blk] = 0.5 * ((ts + D).min(1) + (ts - D).max(1))
    return u


# ---------------------------------------------------------------- refinado P1
def polish(lat: Lattice, m, K, u0, outer=60, inner=8, rho=1 / np.pi, tol=1e-7):
    """Mayorización: 1-cos(d) <= cuadrática de curvatura 1; ADMM para |grad u|<=K."""
    a = lat.weight * rho * np.abs(m)
    th = np.angle(m)
    G = sp.vstack([lat.Gx, lat.Gy]).tocsr()
    T = lat.tri.shape[0]
    ar = np.full(T, lat.h**2 / 2)
    beta = 4 * rho * max(np.abs(m).mean(), 1e-12) / K**2
    Mw = np.r_[ar, ar] * beta
    GtM = (G.T.multiply(Mw)).tocsr()
    lu = splu((sp.diags(a + 1e-12 * a.max()) + GtM @ G).tocsc())
    u = u0.copy()
    g = G @ u
    lam = np.zeros_like(g)

    def proj(v):
        r = np.hypot(v[:T], v[T:])
        s = np.minimum(1, K / np.maximum(r, 1e-300))
        return np.r_[v[:T] * s, v[T:] * s]

    best = feasible(lat, u, K)
    bc = nodal_cost(lat, m, best, rho)
    g = proj(g)
    stall = 0
    for _ in range(outer):
        v = u - np.sin(u - th)
        rhs = a * v
        for _ in range(inner):
            u = lu.solve(rhs + GtM @ (g - lam))
            Gu = G @ u
            g = proj(Gu + lam)
            lam += Gu - g
        f = feasible(lat, u, K)
        c = nodal_cost(lat, m, f, rho)
        if c < bc - tol * max(bc, 1e-9):
            stall = 0
        else:
            stall += 1
        if c < bc:
            best, bc = f, c
        if stall >= 6:
            break
    return best, bc


def feasible(lat, u, K):
    s = K / max(lat.grad_norm(u).max(), 1e-300)
    if s >= 1:
        return u.copy()
    c = np.average(u, weights=lat.weight)
    return c + (u - c) * s * (1 - 1e-12)


def solve_policy(lat, m, K, paths=None, coarse=None, m_coarse=None, extra=(), rho=1 / np.pi):
    """Multiarranque: cortes, corte mínimo grueso y arranques dados. Devuelve (Policy, coste)."""
    starts = [np.asarray(u, float) for u in extra]
    if paths is not None:
        starts.append(cut_policy(lat, m, K, paths))
    if coarse is not None:
        uc, _ = mincut_policy(coarse, m_coarse, K, rho=rho)
        starts.append(coarse.interpolate(uc, np.clip(lat.x, -1, 1), np.clip(lat.y, -1, 1)))
    res = [polish(lat, m, K, s, rho=rho) for s in starts]
    k = int(np.argmin([c for _, c in res]))
    return Policy(lat, res[k][0], K), res[k][1]
