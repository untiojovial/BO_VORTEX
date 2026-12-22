"""Localización de ceros de un campo complejo y sus grados sobre la retícula."""
from __future__ import annotations

import numpy as np

from .lattice import Lattice


def _wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


def boundary_degree(field, n=2000):
    """Índice de la fase sobre el borde, calculado sin la retícula."""
    v = field(np.exp(2j * np.pi * np.arange(n + 1) / n))
    if np.abs(v).min() < 1e-12:
        raise ValueError("el campo se anula en el borde")
    return int(round(_wrap(np.diff(np.angle(v))).sum() / (2 * np.pi)))


def locate(lat: Lattice, values, field=None, newton=8):
    """Devuelve (ceros, grados) por índice de fase en cada triángulo.

    Si el campo tiene evaluador se refina con Newton (jacobiano por diferencias
    centradas). Los ceros fuera del disco se descartan. Un valor nodal nulo se
    desplaza una cantidad del orden del error de máquina para no partir el índice.
    """
    v = np.array(values, complex)
    tiny = np.abs(v) < 1e-13 * np.abs(v).max()
    v[tiny] = 1e-10 * np.abs(v).max() * np.exp(1j * 0.7345)
    t = lat.tri
    ang = np.angle(v)
    # orientación positiva: el triángulo inferior ya lo es, el superior se invierte
    C = t.shape[0] // 2
    t = np.vstack([t[:C], t[C:][:, [0, 2, 1]]])
    a = ang[t]
    q = np.rint(sum(_wrap(a[:, (k + 1) % 3] - a[:, k]) for k in range(3)) / (2 * np.pi)).astype(int)
    hit = np.nonzero(q)[0]
    zs, qs = [], []
    for k in hit:
        p, w = lat.z[t[k]], v[t[k]]
        A = np.array([[(w[1] - w[0]).real, (w[2] - w[0]).real],
                      [(w[1] - w[0]).imag, (w[2] - w[0]).imag]])
        s = np.linalg.solve(A, [-w[0].real, -w[0].imag])
        z = p[0] + s[0] * (p[1] - p[0]) + s[1] * (p[2] - p[0])
        if field is not None:
            z = _newton(field, z, lat.h, newton)
        if abs(z) < 1:
            zs.append(z)
            qs.append(q[k])
    return np.array(zs, complex), np.array(qs, int)


def _newton(field, z, h, it):
    z0, e = z, 1e-6
    for _ in range(it):
        w, dx, dy = field(np.array([z, z + e, z + 1j * e]))[0], None, None
        s = field(np.array([z + e, z - e, z + 1j * e, z - 1j * e]))
        dx, dy = (s[0] - s[1]) / (2 * e), (s[2] - s[3]) / (2 * e)
        J = np.array([[dx.real, dy.real], [dx.imag, dy.imag]])
        if abs(np.linalg.det(J)) < 1e-14:
            return z0
        d = np.linalg.solve(J, [-w.real, -w.imag])
        z = z + d[0] + 1j * d[1]
        if abs(z - z0) > 2 * h:
            return z0
    return z
