"""Valor de información de un paso.

Con una biblioteca finita de políticas admisibles {u_l}, el valor desplegable es el
máximo de funcionales lineales de la media posterior. El KG acoplado se reduce al KG
clásico de creencias correladas y es una cota inferior de V_K en cada media.
"""
from __future__ import annotations

import numpy as np

from . import charges, policy as pl


def normal_nodes(n):
    """Cuadratura N(0,1): Gauss-Legendre compuesta, estable con integrandos con picos."""
    g, w = np.polynomial.legendre.leggauss(8)
    e = np.linspace(-6, 6, n + 1)
    h, m = np.diff(e) / 2, (e[1:] + e[:-1]) / 2
    x = (m[:, None] + h[:, None] * g).ravel()
    p = (h[:, None] * w).ravel() * np.exp(-x**2 / 2)
    return x, p / p.sum()


class PolicyLibrary:
    def __init__(self, lat, K, rho=1 / np.pi):
        self.lat, self.K, self.rho, self.U = lat, K, rho, []

    def add(self, u):
        self.U.append(np.asarray(u))

    def functionals(self):
        return self.lat.weight * self.rho * np.exp(-1j * np.array(self.U))   # (L, n)

    def best_start(self, m):
        return self.U[int(np.argmax((self.functionals() @ m).real))]

    def solve(self, m, paths=None, extra=()):
        starts = list(extra) + ([self.best_start(m)] if self.U else [])
        P, c = pl.solve_policy(self.lat, m, self.K, paths=paths, extra=starts)
        self.add(P.u)
        return P, c


def kg_library_gp(lib, m, B, nodes=24):
    """E max_l (a_l + b_{lq} Z) - max_l a_l para cada consulta q."""
    A = lib.functionals()
    a, b = (A @ m).real, (A @ B).real
    x, p = normal_nodes(nodes)
    return np.array([p @ (a[:, None] + b[:, q][:, None] * x).max(0) for q in range(B.shape[1])]) - a.max()


def kg_library_mixture(A, post, menu, sigma, step=1.0):
    """A[l,j] = valor de la política l en el campo j. Devuelve E max_l por consulta."""
    out = []
    for z, u in menu:
        W, pr = post.fantasies(z, u, sigma, step)
        out.append(pr @ (W @ A.T).max(1))
    return np.array(out)


def pointwise_kg(weights, m, B, nodes=10):
    """KG integrado que optimiza cada contexto por separado: E int rho|m'| - int rho|m|."""
    x, p = normal_nodes(nodes)
    out = np.empty(B.shape[1])
    for q in range(B.shape[1]):
        out[q] = weights @ (np.abs(m[:, None] + B[:, q][:, None] * x) @ p)
    return out - weights @ np.abs(m)


def nodal_phase_speed(lat, m):
    gx, gy = lat.Gx @ m, lat.Gy @ m
    t = lat.tri
    mt = m[t].mean(1)
    s = np.hypot((np.conj(mt) * gx).imag, (np.conj(mt) * gy).imag) / np.maximum(np.abs(mt) ** 2, 1e-12)
    num, den = np.zeros(lat.n), np.zeros(lat.n)
    for c in range(3):
        np.add.at(num, t[:, c], s)
        np.add.at(den, t[:, c], 1)
    return num / den


class TransportProxy:
    """2 pi T_w/K (``finite=False``) o 2 pi T_{w_K} (``finite=True``) de una media nodal."""

    def __init__(self, lat, graph, K, finite=True, rho=1 / np.pi):
        self.lat, self.g, self.K, self.finite, self.rho = lat, graph, K, finite, rho

    def cost(self, m):
        lat = self.lat
        zs, qs = charges.locate(lat, m)
        if np.any(np.abs(qs) > 1):
            zs, qs = np.repeat(zs, np.abs(qs)), np.repeat(np.sign(qs), np.abs(qs))
        w = np.abs(m) * self.rho / (self.K + (nodal_phase_speed(lat, m) if self.finite else 0))
        c = 1 - 1e-9
        return 2 * np.pi * self.g.value(lambda z: lat.interpolate(w, z.real * c, z.imag * c), zs, qs)


def proxy_kg_gp(proxy, weights, m, B, subset=None, n=5):
    """Adquisición de transporte: cambio puntual + reducción esperada del coste."""
    x, g = np.polynomial.hermite_e.hermegauss(n)
    g = g / g.sum()
    pt = pointwise_kg(weights, m, B)
    c0 = proxy.cost(m)
    out = np.full(B.shape[1], -np.inf)
    for q in (range(B.shape[1]) if subset is None else subset):
        out[q] = pt[q] + c0 - sum(gi * proxy.cost(m + B[:, q] * xi) for xi, gi in zip(x, g))
    return out
