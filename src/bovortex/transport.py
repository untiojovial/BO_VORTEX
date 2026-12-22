"""Transporte de cargas con métrica conforme w y borde colapsado.

T_w = coste mínimo de emparejar cargas opuestas o llevarlas al borde.
Las distancias se calculan con Dijkstra sobre un grafo de muchas direcciones; cada
arista integra w por Simpson, así que todo camino del grafo es un camino real
(distancia por exceso, salvo cuadratura).
"""
from __future__ import annotations

from dataclasses import dataclass
from math import gcd

import networkx as nx
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra


def _offsets(radius):
    out = []
    for i in range(0, radius + 1):
        for j in range(-radius, radius + 1):
            if (i > 0 or j > 0) and gcd(i, abs(j)) == 1:
                out.append((i, j))
    return out


@dataclass
class TransportResult:
    value: float
    pairs: list            # (i, j) con j=-1 para el borde
    paths: list            # polilíneas complejas
    potentials: np.ndarray
    dist: np.ndarray       # (n, n+1), última columna = borde


class TransportGraph:
    """Grafo fijo del disco; los pesos cambian con el campo."""

    def __init__(self, h=0.04, radius=4):
        m = int(np.ceil(1 / h))
        g = np.arange(-m, m + 1) * h
        X, Y = np.meshgrid(g, g, indexing="ij")
        keep = X**2 + Y**2 < 1 - 1e-12
        idx = -np.ones(X.shape, int)
        idx[keep] = np.arange(keep.sum())
        self.h, self.z = h, (X + 1j * Y)[keep]
        self.n = self.z.size
        I, J = np.nonzero(keep)
        src, dst = [], []
        for di, dj in _offsets(radius):
            a, b = I + di, J + dj
            ok = (a >= 0) & (a < X.shape[0]) & (b >= 0) & (b < X.shape[0])
            t = np.full(I.size, -1)
            t[ok] = idx[a[ok], b[ok]]
            ok = t >= 0
            src.append(np.nonzero(ok)[0])
            dst.append(t[ok])
        self.src, self.dst = np.concatenate(src), np.concatenate(dst)
        self.len = np.abs(self.z[self.src] - self.z[self.dst])
        self.mid = (self.z[self.src] + self.z[self.dst]) / 2
        # salida al borde: nodos a menos de 2h, por el radio
        r = np.abs(self.z)
        self.bnd = np.nonzero(1 - r < 2 * h)[0]
        self.bnd_pt = self.z[self.bnd] / r[self.bnd]

    def distances(self, weight, zeros):
        """Distancias w-geodésicas entre ceros y de cada cero al borde."""
        zeros = np.asarray(zeros, complex)
        k = zeros.size
        wn = weight(self.z)
        wm = weight(self.mid)
        c = self.len * (wn[self.src] + 4 * wm + wn[self.dst]) / 6
        wb = weight(np.concatenate([self.bnd_pt, (self.bnd_pt + self.z[self.bnd]) / 2]))
        nb = self.bnd.size
        cb = np.abs(self.bnd_pt - self.z[self.bnd]) * (wn[self.bnd] + 4 * wb[nb:] + wb[:nb]) / 6
        # Nodos extra: origen de cada cero (n+i), destino de cada cero (n+k+i) y borde
        # (n+2k). El grafo es dirigido: nadie atraviesa el borde ni otro cero.
        rows = [self.src, self.dst, self.bnd]
        cols = [self.dst, self.src, np.full(nb, self.n + 2 * k)]
        vals = [c, c, cb]
        sim = np.array([1, 4, 2, 4, 2, 4, 2, 4, 1]) / 24
        t = np.linspace(0, 1, 9)
        for i, a in enumerate(zeros):
            d = np.abs(self.z - a)
            near = np.nonzero(d < 4 * self.h)[0]
            v = d[near] * (weight(a + (self.z[near][:, None] - a) * t) @ sim)
            rows += [np.full(near.size, self.n + i), near]
            cols += [near, np.full(near.size, self.n + k + i)]
            vals += [v, v]
            if 1 - abs(a) < 4 * self.h:
                e = a / abs(a)
                rows.append([self.n + i])
                cols.append([self.n + 2 * k])
                vals.append([abs(e - a) * (weight(a + (e - a) * t) @ sim)])
            for j, a2 in enumerate(zeros):
                if j != i and abs(a2 - a) < 4 * self.h:
                    rows.append([self.n + i])
                    cols.append([self.n + k + j])
                    vals.append([abs(a2 - a) * (weight(a + (a2 - a) * t) @ sim)])
        vals = np.maximum(np.concatenate(vals), 1e-300)
        N = self.n + 2 * k + 1
        G = sp.csr_matrix((vals, (np.concatenate(rows), np.concatenate(cols))), (N, N))
        D, P = dijkstra(G, directed=True, indices=np.arange(self.n, self.n + k),
                        return_predecessors=True)
        self._P = P
        D = D[:, self.n + k:].copy()
        D[np.arange(k), np.arange(k)] = 0
        return D

    def path(self, k, i, j, zeros):
        """Camino del cero i al cero j, o al borde si j=-1."""
        node = self.n + (2 * k if j < 0 else k + j)
        pts = [None if j < 0 else complex(zeros[j])]
        while True:
            node = self._P[i, node]
            if node == self.n + i:
                break
            pts.append(self.z[node])
        pts = pts[::-1]
        if j < 0:
            last = pts[-2] if len(pts) > 1 else complex(zeros[i])
            pts[-1] = last / abs(last)
        return np.array([complex(zeros[i])] + pts)

    def path_costs(self, paths, amplitudes):
        """Coste de un sistema de caminos para varios pesos (funciones z->w)."""
        out = np.zeros(len(amplitudes))
        s = (np.arange(8) + 0.5) / 8
        for P in paths:
            a, b = P[:-1][:, None], P[1:][:, None]
            z = a + (b - a) * s
            L = np.abs(P[1:] - P[:-1]) / 8
            out += np.array([(L[:, None] * w(z)).sum() for w in amplitudes])
        return out

    def value(self, weight, zeros, degrees):
        """Solo T_w, sin caminos ni potenciales."""
        if len(zeros) == 0:
            return 0.0
        return match(self.distances(weight, zeros), np.asarray(degrees))[0]

    def solve(self, weight, zeros, degrees):
        zeros, degrees = np.asarray(zeros, complex), np.asarray(degrees, int)
        k = zeros.size
        if k == 0:
            return TransportResult(0.0, [], [], np.zeros(0), np.zeros((0, 1)))
        D = self.distances(weight, zeros)
        value, pairs = match(D, degrees)
        paths = [self.path(k, i, j, zeros) for i, j in pairs]
        return TransportResult(value, pairs, paths, dual_potentials(D, degrees), D)


def match(D, q):
    """Emparejamiento de coste mínimo (cargas +-1) con borde de capacidad libre."""
    k = len(q)
    if np.any(np.abs(q) != 1):
        raise ValueError("solo cargas simples")
    G = nx.Graph()
    for i in range(k):
        G.add_edge(("c", i), ("b", i), weight=D[i, k])
        for j in range(i + 1, k):
            G.add_edge(("b", i), ("b", j), weight=0.0)
            if q[i] != q[j]:
                G.add_edge(("c", i), ("c", j), weight=min(D[i, j], D[j, i]))
    M = nx.min_weight_matching(G)
    val, pairs = 0.0, []
    for a, b in M:
        if a[0] == "b" and b[0] == "b":
            continue
        if a[0] == "b":
            a, b = b, a
        if b[0] == "b":
            pairs.append((a[1], -1))
            val += D[a[1], k]
        else:
            i, j = sorted((a[1], b[1]))
            pairs.append((i, j))
            val += min(D[i, j], D[j, i])
    return val, sorted(pairs)


def dual_potentials(D, q):
    """max sum q_i a_i  s.a. |a_i|<=d(i,borde), |a_i-a_j|<=d(i,j)."""
    from scipy.optimize import linprog
    k = len(q)
    A, b = [], []
    for i in range(k):
        for j in range(k):
            if i != j:
                row = np.zeros(k)
                row[i], row[j] = 1, -1
                A.append(row)
                b.append(min(D[i, j], D[j, i]))
    r = linprog(-np.asarray(q, float), A_ub=np.array(A) if A else None, b_ub=b or None,
                bounds=[(-D[i, k], D[i, k]) for i in range(k)], method="highs")
    return r.x


def phase_speed(field, z, e=1e-5):
    """|grad arg m| por diferencias centradas de Im(conj(m) grad m)/|m|^2."""
    m = field(z)
    dx = (field(z + e) - field(z - e)) / (2 * e)
    dy = (field(z + 1j * e) - field(z - 1j * e)) / (2 * e)
    a2 = np.maximum(np.abs(m) ** 2, 1e-300)
    return np.hypot((np.conj(m) * dx).imag, (np.conj(m) * dy).imag) / a2


def weight_limit(field, density=lambda z: 1 / np.pi):
    return lambda z: density(z) * np.abs(field(z))


def weight_finite(field, K, density=lambda z: 1 / np.pi):
    """w_K = rho |m| / (K + |grad arg m|): C_K >= 2 pi T_{w_K} para todo K."""
    return lambda z: density(z) * np.abs(field(z)) / (K + phase_speed(field, z))
