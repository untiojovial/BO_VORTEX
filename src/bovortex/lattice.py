"""Retícula cuadrada que cubre el disco, con triangulación P1 estructurada.

Los triángulos cubren todo el disco (que es convexo), de modo que una función P1
con |grad| <= K en cada triángulo es K-Lipschitz en el disco, sin extensión.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp


@dataclass(frozen=True)
class Lattice:
    h: float
    x: np.ndarray
    y: np.ndarray
    index: np.ndarray      # (N,N) -> nodo o -1
    tri: np.ndarray        # (T,3)
    weight: np.ndarray     # integral de la función sombrero sobre el disco
    Gx: sp.csr_matrix
    Gy: sp.csr_matrix
    area: np.ndarray

    @property
    def z(self):
        return self.x + 1j * self.y

    @property
    def n(self):
        return self.x.size

    def grad_norm(self, u):
        return np.hypot(self.Gx @ u, self.Gy @ u)

    def interpolate(self, u, x, y):
        """Evalúa la función P1 en puntos arbitrarios del disco."""
        m = (self.index.shape[0] - 1) // 2
        fx, fy = np.asarray(x) / self.h + m, np.asarray(y) / self.h + m
        i = np.clip(np.floor(fx).astype(int), 0, 2 * m - 1)
        j = np.clip(np.floor(fy).astype(int), 0, 2 * m - 1)
        a, b = fx - i, fy - j
        I = self.index
        u00, u10, u01, u11 = u[I[i, j]], u[I[i + 1, j]], u[I[i, j + 1]], u[I[i + 1, j + 1]]
        low = a >= b
        return np.where(low, u00 + a * (u10 - u00) + b * (u11 - u10),
                        u00 + b * (u01 - u00) + a * (u11 - u01))


def build_lattice(h, sub=16):
    m = int(np.ceil(1 / h - 1e-9))
    g = np.arange(-m, m + 1) * h
    N = g.size
    # celda (i,j) usada si toca el disco abierto
    near = np.where(g[:-1] > 0, g[:-1], np.where(g[1:] < 0, -g[1:], 0))
    use = near[:, None] ** 2 + near[None] ** 2 < 1
    node = np.zeros((N, N), bool)
    for di in (0, 1):
        for dj in (0, 1):
            node[di:N - 1 + di, dj:N - 1 + dj] |= use
    index = -np.ones((N, N), int)
    index[node] = np.arange(node.sum())
    ii, jj = np.nonzero(node)
    x, y = g[ii], g[jj]
    ci, cj = np.nonzero(use)
    n00, n10 = index[ci, cj], index[ci + 1, cj]
    n01, n11 = index[ci, cj + 1], index[ci + 1, cj + 1]
    tri = np.vstack([np.c_[n00, n10, n11], np.c_[n00, n01, n11]])
    T, C = tri.shape[0], ci.size
    r = np.arange(C)
    n = x.size
    one = np.ones(C) / h
    # triángulo inferior: ux=(u10-u00)/h, uy=(u11-u10)/h; superior: ux=(u11-u01)/h, uy=(u01-u00)/h
    Gx = sp.csr_matrix((np.r_[one, -one, one, -one],
                        (np.r_[r, r, r + C, r + C], np.r_[n10, n00, n11, n01])), (T, n))
    Gy = sp.csr_matrix((np.r_[one, -one, one, -one],
                        (np.r_[r, r, r + C, r + C], np.r_[n11, n10, n01, n00])), (T, n))
    # pesos: submuestreo de cada celda con la base P1
    s = (np.arange(sub) + 0.5) / sub
    a, b = np.meshgrid(s, s, indexing="ij")
    a, b = a.ravel(), b.ravel()
    px, py = g[ci][:, None] + a * h, g[cj][:, None] + b * h
    ins = (px**2 + py**2 < 1).astype(float) * (h / sub) ** 2
    low = a >= b
    W = np.zeros(n)
    base = {0: np.where(low, 1 - a, 1 - b), 1: np.where(low, a - b, 0),
            2: np.where(low, 0, b - a), 3: np.where(low, b, a)}
    for k, nod in enumerate((n00, n10, n01, n11)):
        np.add.at(W, nod, ins @ base[k])
    area = np.r_[ins @ low, ins @ (~low)]
    return Lattice(h, x, y, index, tri, W, Gx, Gy, area)
