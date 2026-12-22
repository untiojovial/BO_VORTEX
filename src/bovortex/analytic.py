"""Cotas cerradas de la sección 2 y 3 de la propuesta (precisión arbitraria con mpmath).

Este módulo solo contiene fórmulas. Las integrales directas con las que se
contrastan viven en ``ramp_quadrature`` y no comparten código con él.
"""
from __future__ import annotations

from dataclasses import dataclass

import mpmath as mp


@dataclass(frozen=True)
class Witness:
    K: float = 16
    b: float = 20
    eta: str | float = "0.99"
    sigma: str | float = "0.25"

    def mp(self):
        return mp.mpf(self.K), mp.mpf(self.b), mp.mpf(self.eta), mp.mpf(self.sigma)


def lower_bound_no_data(K):
    """B_K = 2 int_0^1 r^2/(1+Kr) dr en forma cerrada."""
    K = mp.mpf(K)
    return (1 - 2 / K + 2 * mp.log(1 + K) / K**2) / K


def error_probability(b, eta, sigma, n=1):
    b, eta, sigma = map(mp.mpf, (b, eta, sigma))
    return mp.ncdf(-mp.sqrt(n) * eta * mp.tanh(b) / sigma)


def scaled_upper_correct(K, b, eta):
    K, b, eta = map(mp.mpf, (K, b, eta))
    c = mp.pi - 4 / mp.pi
    return (1 - eta + eta * mp.pi**2 / (12 * b**2)
            + c / K * (1 - eta + eta * mp.log(2) / b)
            + (1 + eta) * mp.pi**3 / (24 * K**2))


def scaled_upper_wrong(K, eta):
    K, eta = map(mp.mpf, (K, eta))
    c = mp.pi - 4 / mp.pi
    return (1 + eta) * (1 + c / K + mp.pi**3 / (24 * K**2))


def upper_bound_one_query(w: Witness = Witness()):
    K, b, eta, sigma = w.mp()
    p = error_probability(b, eta, sigma)
    return ((1 - p) * scaled_upper_correct(K, b, eta) + p * scaled_upper_wrong(K, eta)) / K


def guaranteed_reduction(w: Witness = Witness(), eps=0):
    """Reducción relativa garantizada con un modo secundario de peso ``eps``."""
    eps = mp.mpf(eps)
    B, A = lower_bound_no_data(w.K), upper_bound_one_query(w)
    return 1 - ((1 - eps) * A + eps) / ((1 - eps) * B)
