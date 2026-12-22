"""Medición Y = Re(F(z)e^{-iu}) + ruido (u = k a) y dos posteriores: mezcla finita y GP vectorial."""
from __future__ import annotations

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import logsumexp


def reading_mean(F_at_z, u):
    return (F_at_z * np.exp(-1j * u)).real


def observe(field, z, u, sigma, rng):
    return float(reading_mean(field(np.array([z]))[0], u) + sigma * rng.normal())


class FiniteMixture:
    """Pesos sobre J campos conocidos."""

    def __init__(self, fields, logw=None):
        self.fields = list(fields)
        self.logw = np.zeros(len(self.fields)) if logw is None else np.array(logw, float)
        self.logw -= logsumexp(self.logw)

    @property
    def w(self):
        return np.exp(self.logw)

    def mean(self, z):
        return sum(p * f(z) for p, f in zip(self.w, self.fields))

    def coefs(self, z, u):
        return np.array([reading_mean(f(np.array([z]))[0], u) for f in self.fields])

    def updated(self, z, u, y, sigma):
        return FiniteMixture(self.fields, self.logw - (y - self.coefs(z, u)) ** 2 / (2 * sigma**2))

    def fantasies(self, z, u, sigma, step=1.0):
        """Pesos futuros (S,J) y probabilidades (S,) por trapecio en y con paso ``step*sigma``.

        sum_s pr_s W_sj = w_j sum_s h N(y_s; c_j, sigma^2), que es w_j salvo un error
        2 exp(-2 pi^2/step^2): la martingala se conserva casi exactamente. Gauss-Hermite
        por componente no la conserva cuando sigma es pequeño frente a la separación.
        """
        c = self.coefs(z, u)
        h = step * sigma
        y = np.arange(c.min() - 7 * sigma, c.max() + 7 * sigma + h, h)
        L = self.logw - (y[:, None] - c) ** 2 / (2 * sigma**2)
        t = logsumexp(L, axis=1)
        return np.exp(L - t[:, None]), np.exp(t) * step / np.sqrt(2 * np.pi)


class VectorGP:
    """Dos componentes independientes con núcleo RBF común; lecturas proyectadas."""

    def __init__(self, ell=0.5, var=1.0, sigma=0.2):
        self.ell, self.var, self.sigma = ell, var, sigma
        self.z, self.u, self.y = np.zeros(0, complex), np.zeros(0), np.zeros(0)
        self._fit()

    def k(self, a, b):
        return self.var * np.exp(-np.abs(np.asarray(a)[..., None] - b) ** 2 / (2 * self.ell**2))

    def _fit(self):
        n = self.z.size
        if n:
            A = self.k(self.z, self.z) * np.cos(self.u[:, None] - self.u) + self.sigma**2 * np.eye(n)
            self._cho = cho_factor(A, lower=True)
            self.alpha = cho_solve(self._cho, self.y)

    def updated(self, z, u, y):
        g = VectorGP(self.ell, self.var, self.sigma)
        g.z, g.u, g.y = np.append(self.z, z), np.append(self.u, u), np.append(self.y, y)
        g._fit()
        return g

    def mean(self, z):
        z = np.asarray(z, complex)
        if not self.z.size:
            return np.zeros(z.shape, complex)
        return self.k(z, self.z) @ (self.alpha * np.exp(1j * self.u))

    def beta(self, z, zq, uq):
        """Dirección de cambio: m' = m + beta Z, Z~N(0,1). Forma (len(z), Q)."""
        e = np.exp(1j * uq)
        C = self.k(z, zq) * e
        v = np.full(len(zq), self.var)
        if self.z.size:
            Kq = self.k(self.z, zq) * np.cos(self.u[:, None] - uq)
            S = cho_solve(self._cho, Kq)
            C = C - (self.k(z, self.z) * np.exp(1j * self.u)) @ S
            v = v - np.sum(Kq * S, axis=0)
        return C / np.sqrt(v + self.sigma**2), v
