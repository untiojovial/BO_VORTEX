"""Evaluación independiente: malla polar propia, sin pesos nodales ni ángulos del solver."""
from __future__ import annotations

import numpy as np


class PolarEvaluator:
    def __init__(self, nr=160, nt=512, density=None):
        x, w = np.polynomial.legendre.leggauss(nr)
        r = (x + 1) / 2
        t = 2 * np.pi * (np.arange(nt) + 0.5) / nt
        R, T = np.meshgrid(r, t, indexing="ij")
        self.x, self.y = (R * np.cos(T)).ravel(), (R * np.sin(T)).ravel()
        self.z = self.x + 1j * self.y
        rho = 1 / np.pi if density is None else density(self.z)
        self.w = (np.repeat(w / 2 * r, nt)) * 2 * np.pi / nt * rho

    def pointwise(self, field):
        return float(self.w @ np.abs(field(self.z)))

    def value(self, field, policy):
        """int rho Re(F e^{-iu})."""
        u = policy(self.x, self.y)
        F = field(self.z)
        return float(self.w @ (F.real * np.cos(u) + F.imag * np.sin(u)))

    def cost(self, field, policy):
        return self.pointwise(field) - self.value(field, policy)


def empirical_lipschitz(policy, n=200_000, seed=0):
    """Mayor cociente incremental observado en pares aleatorios del disco."""
    rng = np.random.default_rng(seed)
    z = np.sqrt(rng.random(n)) * np.exp(2j * np.pi * rng.random(n))
    w = z + 10 ** rng.uniform(-4, 0, n) * np.exp(2j * np.pi * rng.random(n))
    ok = np.abs(w) < 1
    z, w = z[ok], w[ok]
    d = np.abs(policy(z.real, z.imag) - policy(w.real, w.imag))
    return float((d / np.abs(z - w)).max())
