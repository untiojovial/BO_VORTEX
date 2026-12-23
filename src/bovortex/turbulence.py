"""Óptica ondulatoria: fuente puntual -> pantallas de Kolmogorov -> campo complejo en la pupila.

Onda esférica en coordenadas escaladas (equivale a onda plana con distancias efectivas).
La intensidad del centelleo se fija con la varianza de Rytov de log-amplitud.
"""
from __future__ import annotations

import numpy as np


def _bin_gain(k=6, m=16):
    """Media de f^2 PSD en cada celda entre su valor central; la PSD es tan empinada que el centro subestima."""
    i = np.arange(-k, k + 1)
    o = (np.arange(m) + 0.5) / m - 0.5
    a = (i[:, None] + o).ravel()
    q = (np.hypot(a[:, None], a[None]) ** (-5 / 3)).reshape(2 * k + 1, m, 2 * k + 1, m).mean((1, 3))
    c = np.hypot(i[:, None], i[None]).astype(float)
    c[k, k] = np.inf
    return q / np.where(np.isinf(c), 1, c) ** (-5 / 3)


_GAIN, _GK = _bin_gain(), 6


def kolmogorov_screen(rng, N, dx, r0, sub=4):
    """Dos pantallas de fase independientes (real e imaginaria) con PSD de Kolmogorov y subarmónicos."""
    def psd(f):
        with np.errstate(divide="ignore"):
            p = 0.023 * r0 ** (-5 / 3) * f ** (-11 / 3)
        return np.where(f > 0, p, 0)
    gain = np.ones((N, N))
    g = np.arange(-_GK, _GK + 1)
    gain[np.ix_(g, g)] = _GAIN
    df = 1 / (N * dx)
    f = np.fft.fftfreq(N, dx)
    F = np.hypot(f[:, None], f[None])
    c = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) * np.sqrt(psd(F) * gain) * df
    s = np.fft.ifft2(c) * N * N
    x = (np.arange(N) - N // 2) * dx
    for p in range(1, sub + 1):
        d = df / 3**p
        k = np.array([-1, 0, 1]) * d
        FX, FY = np.meshgrid(k, k, indexing="ij")
        c = (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) * np.sqrt(psd(np.hypot(FX, FY)) * _GAIN[_GK - 1:_GK + 2, _GK - 1:_GK + 2]) * d
        E = np.exp(2j * np.pi * np.outer(x, k))
        s = s + E @ c @ E.T
    return (s - s.mean())


def pupil_field(rng, rytov, D_r0, N=512, L=4.8, screens=8):
    """Campo en la pupila de diámetro 2 (radio 1), muestreado en un cuadrado de lado L.

    Onda plana y turbulencia uniforme: sigma2_chi = 0,307 Cn2 k^{7/6} z^{11/6}; r0 = (0,423 k^2 Cn2 z)^{-3/5}.
    Fijadas sigma2 y D/r0, el número de Fresnel de r0 queda determinado:
    sigma2 = 0,307/0,423 (z/(k r0^2))^{5/6}.
    """
    r0 = 2 / D_r0
    z_k = r0**2 * (rytov * 0.423 / 0.307) ** (6 / 5)              # z/k
    dx = L / N
    f = np.fft.fftfreq(N, dx)
    f2 = f[:, None] ** 2 + f[None] ** 2
    H = np.exp(-0.5j * (z_k / screens) * (2 * np.pi) ** 2 * f2)    # paso entre pantallas
    Hh = np.exp(-0.25j * (z_k / screens) * (2 * np.pi) ** 2 * f2)
    r0s = r0 * screens ** (3 / 5)
    U = np.ones((N, N), complex)
    ph = []
    while len(ph) < screens:
        s = kolmogorov_screen(rng, N, dx, r0s)
        ph += [s.real, s.imag]
    for i in range(screens):                                      # pantalla en el centro de cada tramo
        U = np.fft.ifft2(np.fft.fft2(U) * Hh)
        U = np.fft.ifft2(np.fft.fft2(U * np.exp(1j * ph[i])) * Hh)
    x = (np.arange(N) - N // 2) * dx
    return x, U


def residues(U):
    """Carga topológica en cada celda de la malla."""
    t = np.angle(U)
    w = lambda a: (a + np.pi) % (2 * np.pi) - np.pi
    a, b = w(np.diff(t, axis=0)), w(np.diff(t, axis=1))
    return np.rint((a[:, :-1] + b[1:, :] - a[:, 1:] - b[:-1, :]) / (2 * np.pi)).astype(int)
