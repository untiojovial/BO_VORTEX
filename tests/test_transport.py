import itertools

import numpy as np
import pytest

from bovortex import charges, fields, lattice, ramp_quadrature as rq, transport as tr
from bovortex.analytic import lower_bound_no_data

G = tr.TransportGraph(h=0.04, radius=5)
LAT = lattice.build_lattice(1 / 24)


@pytest.mark.parametrize("K", [4, 16, 64])
def test_finite_K_weight_reproduces_BK(K):
    f = fields.binary_defect(0, 0.9, 5)
    T = G.solve(tr.weight_finite(f, K), [0j], [1]).value
    assert 2 * np.pi * T == pytest.approx(float(lower_bound_no_data(K)), rel=3e-3)


@pytest.mark.parametrize("t,K", [(1, 16), (0.5, 8), (-1, 32)])
def test_finite_K_weight_signed(t, K):
    f = fields.binary_defect(t, 0.7, 8)
    T = G.solve(tr.weight_finite(f, K), [0j], [1])
    assert 2 * np.pi * T.value == pytest.approx(rq.circulation_lower_bound(K, 8, 0.7, t), rel=5e-3)
    assert np.sign(T.paths[0][-1].real) == -np.sign(t)   # sale por el lado barato


def test_euclidean_metric_is_nearly_isotropic():
    rng = np.random.default_rng(1)
    z = 0.6 * np.exp(2j * np.pi * rng.random(12)) * rng.random(12)
    D = G.distances(lambda x: np.ones(np.shape(x)), z)
    E = np.abs(z[:, None] - z[None])
    assert np.all(D[:, :-1] >= E - 1e-9)
    assert np.all(D[:, :-1] <= E * 1.012 + 1e-9)
    assert np.allclose(D[:, -1], 1 - np.abs(z), rtol=0.02)


def test_matching_against_bruteforce_and_duality():
    rng = np.random.default_rng(3)
    for _ in range(15):
        k = rng.integers(1, 6)
        z = rng.normal(size=k) + 1j * rng.normal(size=k)
        b = rng.random(k) * 2
        D = np.abs(z[:, None] - z[None])
        D = np.minimum(D, b[:, None] + b[None]) * (1 - np.eye(k))
        # cierre métrico de la distancia al borde
        b = np.min(D + b[None], axis=1)
        q = rng.choice([-1, 1], k)
        val, _ = tr.match(np.c_[D, b], q)
        best = np.inf
        pos, neg = np.nonzero(q > 0)[0], np.nonzero(q < 0)[0]
        for m in range(min(len(pos), len(neg)) + 1):
            for P in itertools.combinations(pos, m):
                for Q in itertools.permutations(neg, m):
                    rest = [i for i in range(k) if i not in P and i not in Q]
                    best = min(best, sum(D[i, j] for i, j in zip(P, Q)) + b[rest].sum())
        assert val == pytest.approx(best)
        assert np.dot(q, tr.dual_potentials(np.c_[D, b], q)) == pytest.approx(best)


@pytest.mark.parametrize("seed", range(6))
def test_charges_match_prescribed(seed):
    rng = np.random.default_rng(seed)
    z, q = fields.random_zeros(rng, 3, 2)
    f = fields.with_amplitude(fields.vortex_phase_field(z, q), fields.random_log_amplitude(rng))
    a, d = charges.locate(LAT, f(LAT.z), f)
    assert len(a) == 5 and d.sum() == charges.boundary_degree(f) == 1
    for w, s in zip(z, q):
        k = np.argmin(np.abs(a - w))
        assert abs(a[k] - w) < 1e-8 and d[k] == s


def test_zero_on_a_node_is_counted_once():
    f = fields.binary_defect(0, 0.5, 3)
    a, d = charges.locate(LAT, f(LAT.z), f)
    assert list(d) == [1] and abs(a[0]) < 1e-8


def test_lattice_quadrature_and_gradient():
    assert LAT.weight.sum() == pytest.approx(np.pi, rel=2e-3)
    assert LAT.area.sum() == pytest.approx(np.pi, rel=2e-3)
    u = 2 * LAT.x - 3 * LAT.y
    assert np.allclose(LAT.grad_norm(u), np.hypot(2, 3))
    rng = np.random.default_rng(0)
    p = np.sqrt(rng.random(500)) * np.exp(2j * np.pi * rng.random(500))
    assert np.allclose(LAT.interpolate(u, p.real, p.imag), 2 * p.real - 3 * p.imag)
