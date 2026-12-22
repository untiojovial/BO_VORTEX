"""Campos complejos latentes F: D -> C, densidad y familias sintéticas.

Un campo se representa por una función vectorizada z -> F(z). Los ceros
prescritos se guardan aparte y solo los usan pruebas y evaluación: los
algoritmos localizan cargas con ``charges``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np

UNIFORM = 1 / np.pi


@dataclass(frozen=True)
class Field:
    f: Callable[[np.ndarray], np.ndarray]
    zeros: tuple = ()      # posiciones complejas, solo diagnóstico
    degrees: tuple = ()

    def __call__(self, z):
        return self.f(np.asarray(z, complex))


def vortex_phase_field(zeros, degrees, core=0.35):
    """Producto normalizado de factores (z-z_i) o conjugados; |F0| en [0,1)."""
    zeros, degrees = np.asarray(zeros, complex), np.asarray(degrees, int)

    def f(z):
        out = np.ones(z.shape, complex)
        for a, q in zip(zeros, degrees):
            d = z - a
            fac = d / np.sqrt(np.abs(d) ** 2 + core**2)
            out = out * (fac if q > 0 else np.conj(fac))
        return out

    return Field(f, tuple(zeros), tuple(int(q) for q in degrees))


def with_amplitude(base: Field, g: Callable) -> Field:
    return Field(lambda z: g(np.asarray(z, complex)) * base(z), base.zeros, base.degrees)


def memoized(base: Field, limit=64) -> Field:
    """Recuerda las evaluaciones en arreglos ya vistos (mallas y aristas fijas)."""
    memo = {}

    def f(z):
        key = (z.shape, hash(z.tobytes()))
        if key not in memo:
            if len(memo) >= limit:
                memo.pop(next(iter(memo)))
            memo[key] = base(z)
        return memo[key]

    return Field(f, base.zeros, base.degrees)


def binary_defect(s, eta, b):
    """Campo F_s de la sección 2; ``s`` puede ser la media posterior t."""
    return Field(lambda z: z * (1 + s * eta * np.tanh(b * z.real)), (0j,), (1,))


def random_log_amplitude(rng, scale=0.8, width=0.35, n=12):
    """Amplitud positiva exp(suma de gaussianas) con log-desviación ~ scale."""
    c = np.sqrt(rng.random(n)) * np.exp(2j * np.pi * rng.random(n))
    a = rng.normal(size=n)

    def g(z):
        B = np.exp(-np.abs(z[..., None] - c) ** 2 / (2 * width**2))
        return np.exp(scale * (B @ a) / np.sqrt((B**2).sum(-1) + 0.15))

    return g


def random_zeros(rng, n_plus, n_minus, rmax=0.8, sep=0.25):
    """Ceros separados al menos ``sep`` entre sí."""
    n = n_plus + n_minus
    while True:
        z = rmax * np.sqrt(rng.random(n)) * np.exp(2j * np.pi * rng.random(n))
        d = np.abs(z[:, None] - z[None]) + np.eye(n) * 9
        if n == 1 or d.min() >= sep:
            return z, np.array([1] * n_plus + [-1] * n_minus)
