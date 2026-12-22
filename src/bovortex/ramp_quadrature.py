"""Integración directa del coste de la política en rampa de la sección 2.2.

Dos rutas independientes: polar con ramas partidas (Gauss-Legendre compuesta) y
cartesiana evaluando la política tal como se entrega al robot.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq


def _panels(edges, n):
    x, w = np.polynomial.legendre.leggauss(n)
    e = np.unique(np.asarray(edges, float))
    h = np.diff(e) / 2
    m = (e[1:] + e[:-1]) / 2
    return (m[:, None] + h[:, None] * x).ravel(), (h[:, None] * w).ravel()


def amplitude(x, b, eta, t):
    return 1 + t * eta * np.tanh(b * x)


def branch_angle(r, K):
    """Raíz en (0, pi) de theta = K r sin(theta). Cero si K r <= 1."""
    if K * r <= 1:
        return 0.0
    f = lambda th: th - K * r * np.sin(th)
    lo = np.arccos(1 / (K * r))  # mínimo de f, donde f < 0
    return brentq(f, lo, np.pi, xtol=1e-15, rtol=1e-15)


def ramp_cost_polar(K, b, eta, t, n=24):
    """Pérdida integrada de u_+ (transición a la izquierda) si E[s]=t.

    Integra 2 r^2 A(r cos th)/pi (1-cos(err)) sobre 0<r<1, 0<th<pi.
    """
    layers = np.array([0.5, 1, 2, 4, 8]) / b
    r_edges = np.concatenate([[0, 1], [1 / K, np.pi / (2 * K)],
                              1 / K + (1 - 1 / K) * np.linspace(0, 1, 9) ** 2, layers])
    r_edges = r_edges[(r_edges >= 0) & (r_edges <= 1)]
    rs, wr = _panels(r_edges, n)
    total = 0.0
    for r, w in zip(rs, wr):
        ths = branch_angle(r, K)
        cuts = [ths, np.pi]
        for ell in np.concatenate([-layers, [0], layers]):
            if abs(ell) < r:
                cuts.append(np.arccos(ell / r))
        cuts = [c for c in cuts if c >= ths]
        th, wt = _panels(cuts, n)
        err = np.maximum(th - K * r * np.sin(th), 0)
        total += w * r * r * np.dot(wt, amplitude(r * np.cos(th), b, eta, t) * (1 - np.cos(err)))
    return 2 * total / np.pi


def policy_plus(x, y, K):
    """u_+ exactamente como en la sección 2.2, con u_+(x,0)=0."""
    return np.sign(y) * np.minimum(np.abs(np.arctan2(y, x)), K * np.abs(y))


def policy_minus(x, y, K):
    return np.pi - policy_plus(-np.asarray(x), y, K)


def ramp_cost_cartesian(K, b, eta, t, side=+1, n=1500):
    """Regla del punto medio cartesiana sobre la recompensa, sin usar simetrías.

    Calcula 2/3 - E[Re(F e^{-iu})] con la política entregada, no con el error angular.
    """
    g = (np.arange(n) + 0.5) / n * 2 - 1
    x, y = np.meshgrid(g, g, indexing="ij")
    r2 = x * x + y * y
    inside = r2 < 1
    x, y = x[inside], y[inside]
    u = policy_plus(x, y, K) if side > 0 else policy_minus(x, y, K)
    A = amplitude(x, b, eta, t)
    loss = A * (np.hypot(x, y) - (x * np.cos(u) + y * np.sin(u)))
    return loss.sum() * (2 / n) ** 2 / np.pi


def circulation_lower_bound(K, b, eta, t, n=60):
    """2 int r^2 (1-|t| eta tanh(b r))/(1+K r) dr, válida para toda política K-Lipschitz."""
    e = np.concatenate([[0, 1], np.array([0.25, 0.5, 1, 2, 4, 8]) / b, [1 / K, 4 / K]])
    r, w = _panels(e[(e >= 0) & (e <= 1)], n)
    return 2 * np.dot(w, r**2 * (1 - abs(t) * eta * np.tanh(b * r)) / (1 + K * r))
