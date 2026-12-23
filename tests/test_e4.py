"""Piezas de E4: entropía del óptimo local, varianza residual y suavizado de fase."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "experiments"))
import e4
from bovortex import fields, lattice, posterior as po


def gp3():
    g = po.VectorGP(0.5, 1.0, 0.2)
    for z, u, y in [(0.3, 0.2, 0.7), (-0.4 + 0.3j, 1.9, -0.5), (0.1 - 0.6j, 4.0, 1.1)]:
        g = g.updated(z, u, y)
    return g


def test_entropy_table_matches_histogram():
    k, H = e4._entropy_table()
    assert H[0] == pytest.approx(np.log(2 * np.pi), abs=1e-10)
    assert np.all(np.diff(H) < 0)
    rng = np.random.default_rng(0)
    for kap in (0.5, 2.0, 5.0):
        a = np.angle(kap + rng.normal(size=400_000) + 1j * rng.normal(size=400_000))
        h, edges = np.histogram(a, 200, (-np.pi, np.pi), density=True)
        mc = -np.sum(h * np.log(np.maximum(h, 1e-300))) * (edges[1] - edges[0])
        assert np.interp(kap, k, H) == pytest.approx(mc, abs=0.01)


def test_component_variance_drops_by_half_beta_squared():
    g, z = gp3(), np.array([0.0, 0.5j, -0.7])
    zq, uq = np.array([0.2 + 0.1j]), np.array([0.9])
    B = g.beta(z, zq, uq)[0][:, 0]
    after = e4.component_var(g.updated(zq[0], uq[0], 0.4), z)
    assert after == pytest.approx(e4.component_var(g, z) - np.abs(B) ** 2 / 2, abs=1e-10)


def test_local_information_is_positive():
    la = lattice.build_lattice(1 / 10)
    v = e4.local_info(gp3(), np.array([0.2, -0.7j, 0.8]), np.array([0.0, 1.0, 2.0]), la)
    assert np.all(v > 0)


@pytest.mark.parametrize("weighted", [False, True])
def test_smoothing_is_exact_without_defects_and_feasible_with_them(weighted):
    L = lattice.build_lattice(1 / 12)
    th = 1.5 * L.z.real - 0.8 * L.z.imag + 3.0            # pendiente 1,7 y cruce de rama
    p = e4.smoothed_policy(L, (1 + 0.3 * L.z.real) * np.exp(1j * th), 4.0, weighted)
    assert np.max(1 - np.cos(p.u - th)) < 1e-8
    f = fields.vortex_phase_field([0.2, -0.3j], [1, 1])
    assert e4.smoothed_policy(L, f(L.z), 8.0, weighted).max_gradient <= 8.0 * (1 + 1e-9)
