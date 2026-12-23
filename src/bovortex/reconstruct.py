"""Decisión de la superficie de un espejo continuo a partir del campo complejo medido.

Entrada: campo F en los píxeles de una cámara cuadrada, dentro de la pupila.
Salida: órdenes de los actuadores. Rendimiento: |sum F e^{-iu}|^2 / (sum |F|)^2.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from ortools.graph.python import min_cost_flow
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.sparse.csgraph import breadth_first_order
from scipy.sparse.linalg import splu

TAU = 2 * np.pi


def wrap(a):
    return (a + np.pi) % TAU - np.pi


class Camera:
    """Píxeles cuadrados de lado ``px`` dentro del disco unidad, sus aristas y sus celdas duales."""

    def __init__(self, px):
        self.px = px
        n = int(np.floor(1 / px))
        g = (np.arange(-n, n) + 0.5) * px
        X, Y = np.meshgrid(g, g, indexing="ij")
        ok = np.hypot(X, Y) < 1
        I = -np.ones(X.shape, int)
        I[ok] = np.arange(ok.sum())
        self.g, self.ok, self.I, self.n = g, ok, I, int(ok.sum())
        self.x, self.y = X[ok], Y[ok]
        self.z = self.x + 1j * self.y
        # celdas duales: bloques 2x2 completos; el resto es el nodo exterior
        cell = (I[:-1, :-1] >= 0) & (I[1:, :-1] >= 0) & (I[:-1, 1:] >= 0) & (I[1:, 1:] >= 0)
        C = -np.ones((I.shape[0] + 1, I.shape[1] + 1), int)       # C[a+1, b+1] = celda (a, b)
        C[1:-1, 1:-1][cell] = np.arange(cell.sum())
        self.nc = int(cell.sum())
        C[C < 0] = self.nc
        a, b = np.nonzero((I[:-1] >= 0) & (I[1:] >= 0))            # aristas en x: celdas (a, b-1) y (a, b)
        ex = (I[a, b], I[a + 1, b], C[a + 1, b], C[a + 1, b + 1])
        a, b = np.nonzero((I[:, :-1] >= 0) & (I[:, 1:] >= 0))      # aristas en y: celdas (a, b) y (a-1, b)
        ey = (I[a, b], I[a, b + 1], C[a + 1, b + 1], C[a, b + 1])
        self.i, self.j, self.right, self.left = (np.concatenate(v) for v in zip(ex, ey))
        m = self.i.size
        r = np.arange(m)
        self.D = sp.csr_matrix((np.r_[-np.ones(m), np.ones(m)], (np.r_[r, r], np.r_[self.i, self.j])), (m, self.n))
        # circulación: cada arista suma con signo opuesto en sus dos celdas
        self.Curl = sp.csr_matrix((np.r_[np.ones(m), -np.ones(m)], (np.r_[self.left, self.right], np.r_[r, r])), (self.nc + 1, m))
        self._lu = splu((self.D.T @ self.D + 1e-9 * sp.eye(self.n)).tocsc())

    def sample(self, x, U):
        """Media coherente del campo fino U (malla x por x) en cada píxel."""
        dx = x[1] - x[0]
        k = int(round(self.px / dx))
        i0 = int(np.argmin(np.abs(x - (self.g[0] - self.px / 2))))
        n = self.g.size
        B = U[i0:i0 + n * k, i0:i0 + n * k].reshape(n, k, n, k).mean((1, 3))
        return B[self.ok]

    def edge(self, w):
        return 0.5 * (w[self.i] + w[self.j])


# ------------------------------------------------------------------ desenvolvimiento
def least_squares(cam, F, w=None):
    d = wrap(cam.D @ np.angle(F))
    if w is None:
        return cam._lu.solve(cam.D.T @ d)
    e = cam.edge(w) + 1e-6 * w.mean()
    return splu((cam.D.T.multiply(e) @ cam.D + 1e-9 * w.mean() * sp.eye(cam.n)).tocsc()).solve(cam.D.T @ (e * d))


def cut_length(cam, phi, w):
    """Peso de las aristas que cruzan un corte, dividido por el peso total."""
    e = cam.edge(w)
    k = np.abs(np.rint((cam.D @ phi - wrap(cam.D @ phi)) / TAU))
    return float(e @ k / e.sum())


def lspv(cam, F, nh=7, w=None, ls=None):
    """LS + valor principal del resto, con desplazamiento h; elige el corte más corto con peso w."""
    w = np.abs(F) ** 2 if w is None else w
    ls = least_squares(cam, F) if ls is None else ls
    best = None
    for h in TAU * np.arange(nh) / nh:
        phi = ls + wrap(np.angle(F) - ls - h) + h
        L = cut_length(cam, phi, w)
        if best is None or L < best[0]:
            best = (L, phi)
    return best[1]


def min_cost_flow_phase(cam, F, w):
    """Desenvolvimiento con saltos de peso mínimo: mínimo de sum w_e |k_e| sin circulación."""
    d = wrap(cam.D @ np.angle(F))
    res = np.rint(cam.Curl @ d / TAU).astype(int)
    e = cam.edge(w)
    c = np.maximum(1, np.rint(e / e.max() * 1e6)).astype(np.int64)
    m = c.size
    f = min_cost_flow.SimpleMinCostFlow()
    cap = np.full(2 * m, max(1, int(np.abs(res).sum())), np.int64)
    arcs = f.add_arcs_with_capacity_and_unit_cost(np.r_[cam.left, cam.right], np.r_[cam.right, cam.left], cap, np.r_[c, c])
    f.set_nodes_supplies(np.arange(cam.nc + 1), res)
    if f.solve() != f.OPTIMAL:
        raise RuntimeError("flujo de coste mínimo no resuelto")
    fl = np.asarray(f.flows(arcs))
    k = fl[:m] - fl[m:]
    g = d - TAU * k
    G = sp.csr_matrix((np.ones(m), (cam.i, cam.j)), (cam.n, cam.n))
    order, pred = breadth_first_order(G, 0, directed=False)
    E = sp.csr_matrix((np.r_[g, -g] + 1e3, (np.r_[cam.i, cam.j], np.r_[cam.j, cam.i])), (cam.n, cam.n))
    step = np.asarray(E[pred[order[1:]], order[1:]]).ravel() - 1e3
    phi = np.zeros(cam.n)
    phi[order[0]] = np.angle(F[order[0]])
    for a, b, s in zip(order[1:], pred[order[1:]], step):
        phi[a] = phi[b] + s
    return phi


def phase_speed(cam, F):
    """|grad arg F| nodal a partir de las diferencias envueltas."""
    d2 = wrap(cam.D @ np.angle(F)) ** 2 / cam.px**2
    r = np.arange(d2.size)
    A = sp.csr_matrix((np.ones(2 * d2.size), (np.r_[cam.i, cam.j], np.r_[r, r])), (cam.n, d2.size))
    return np.sqrt(A @ d2 / 2)


# ------------------------------------------------------------------ espejo
class Facesheet:
    def __init__(self, pitch, coupling=0.15):
        n = int(np.ceil(1 / pitch)) + 1
        k = np.arange(-n, n + 1) * pitch
        X, Y = np.meshgrid(k, k)
        c = (X + 1j * Y).ravel()
        self.pitch, self.c, self.a = pitch, c[np.abs(c) < 1 + 0.75 * pitch], np.log(coupling) / pitch**2

    def basis(self, z):
        return np.exp(self.a * np.abs(np.asarray(z)[:, None] - self.c) ** 2)


def fit(A, phi, w):
    """Órdenes por mínimos cuadrados con peso w y regularización mínima.

    Se resta la media: el pistón no cambia el rendimiento y las influencias gaussianas no lo reproducen.
    """
    phi = phi - np.average(phi, axis=0, weights=w)
    G = A.T @ (w[:, None] * A)
    return np.linalg.solve(G + 1e-6 * np.trace(G) / len(G) * np.eye(len(G)), A.T @ (w * phi if phi.ndim == 1 else w[:, None] * phi))


def efficiency(F, u):
    return float(np.abs(np.sum(F * np.exp(-1j * u))) ** 2 / np.sum(np.abs(F)) ** 2)


def ascend(A, F, c, iters):
    """Mayorización: 1-cos(d) <= curvatura 1. Una factorización y un producto por iteración; monótona."""
    w, th = np.abs(F), np.angle(F)
    G = A.T @ (w[:, None] * A)
    L = cho_factor(G + 1e-6 * np.trace(G) / len(G) * np.eye(len(G)))
    for _ in range(iters):
        u = A @ c
        s = np.angle(np.sum(F * np.exp(-1j * u)))                 # la constante es libre
        c = c + cho_solve(L, A.T @ (w * np.sin(th - u - s)))
    return c


def optimise(A, F, starts, maxiter=300):
    """Máximo local de |sum F e^{-iAc}| desde varios arranques (L-BFGS)."""
    n = np.abs(F).sum()

    def f(c):
        e = F * np.exp(-1j * (A @ c))
        s = e.sum()
        return -np.abs(s) / n, -((np.conj(s) / max(np.abs(s), 1e-300)) * e).imag @ A / n
    r = [minimize(f, c, jac=True, method="L-BFGS-B", options=dict(maxiter=maxiter)) for c in starts]
    return min(r, key=lambda q: q.fun).x
