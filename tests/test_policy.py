import numpy as np
import pytest
import scipy.sparse as sp
from scipy.optimize import linprog

from bovortex import evaluation as ev, fields, lattice, policy as pl, ramp_quadrature as rq, transport as tr

E = ev.PolarEvaluator()
G = tr.TransportGraph(0.05, 4)
FINE = lattice.build_lattice(1 / 24)


def test_mincut_is_global_vs_linear_program():
    """El corte mínimo coincide con la relajación lineal, que es exacta en este problema."""
    lat = lattice.build_lattice(1 / 3)
    rng = np.random.default_rng(0)
    m = lat.z * np.exp(0.5 * rng.normal(size=lat.n))
    K, p, span = 6.0, 3, 3 * np.pi
    u, c = pl.mincut_policy(lat, m, K, p=p, span=span)
    step = K * lat.h / p
    L = int(np.ceil(span / step)) + 1
    lab = np.arange(L) * step - span / 2
    cost = lat.weight[:, None] / np.pi * (np.abs(m)[:, None] - (m[:, None] * np.exp(-1j * lab)).real)
    d = np.diff(cost, axis=1)
    V, n = L - 1, lat.n
    ids = np.arange(n * V).reshape(n, V)
    rows = [(ids[i, l + 1], ids[i, l]) for i in range(n) for l in range(V - 1)]
    for i in range(n):
        for j in range(n):
            dx, dy = round((lat.x[i] - lat.x[j]) / lat.h), round((lat.y[i] - lat.y[j]) / lat.h)
            if (dx, dy) in pl._OFF or (-dx, -dy) in pl._OFF:
                k = int(np.floor(p * np.hypot(dx, dy) + 1e-9))
                rows += [(ids[i, l], ids[j, l - k]) for l in range(k, V)]
    R = np.array(rows)
    A = sp.csr_matrix((np.r_[np.ones(len(R)), -np.ones(len(R))],
                       (np.r_[np.arange(len(R)), np.arange(len(R))], np.r_[R[:, 0], R[:, 1]])), (len(R), n * V))
    r = linprog(d.ravel(), A_ub=A, b_ub=np.zeros(len(R)), bounds=(0, 1), method="highs")
    assert c == pytest.approx(r.fun + cost[:, 0].sum(), abs=1e-8)
    assert pl.nodal_cost(lat, m, u) == pytest.approx(c, abs=1e-12)


@pytest.mark.parametrize("t,K", [(0, 8), (1, 8), (0.4, 16)])
def test_policy_admissible_and_sandwiched(t, K):
    f = fields.binary_defect(t, 0.9, 8)
    T = G.solve(tr.weight_limit(f), [0j], [1])
    lb = 2 * np.pi * G.solve(tr.weight_finite(f, K), [0j], [1]).value
    P, c = pl.solve_policy(FINE, f(FINE.z), K, paths=T.paths)
    cost = E.cost(f, P)
    assert P.max_gradient <= K * (1 + 1e-9)
    assert ev.empirical_lipschitz(P) <= K * (1 + 1e-6)
    assert cost == pytest.approx(c, rel=0.03)
    assert cost >= lb * 0.995                                   # cota inferior (error de grafo ~0,5 %)
    assert cost <= rq.ramp_cost_polar(K, 8, 0.9, t) * 1.03      # no peor que la rampa explícita


def test_multivortex_cut_start_matches_global():
    rng = np.random.default_rng(5)
    z, q = fields.random_zeros(rng, 2, 1)
    f = fields.vortex_phase_field(z, q)
    K = 12
    C = lattice.build_lattice(1 / 14)
    T = G.solve(tr.weight_limit(f), z, q)
    P1, c1 = pl.solve_policy(FINE, f(FINE.z), K, paths=T.paths)
    P2, c2 = pl.solve_policy(FINE, f(FINE.z), K, coarse=C, m_coarse=f(C.z))
    lb = 2 * np.pi * G.solve(tr.weight_finite(f, K), z, q).value
    assert lb * 0.99 <= min(E.cost(f, P1), E.cost(f, P2))
    assert c1 <= c2 * 1.05


def test_zero_free_field_has_zero_cost_for_large_K():
    f = fields.Field(lambda z: (2 + z) * np.exp(1j * z.real))
    P, c = pl.solve_policy(FINE, f(FINE.z), 4.0, paths=[])
    assert E.cost(f, P) < 2e-4


def test_evaluator_is_independent_and_exact():
    f = fields.binary_defect(0.3, 0.9, 8)
    assert E.pointwise(f) == pytest.approx(2 / 3, abs=1e-8)
    assert E.cost(f, lambda x, y: np.arctan2(y, x)) == pytest.approx(0, abs=1e-12)
    ramp = E.cost(f, lambda x, y: rq.policy_plus(x, y, 16))
    assert ramp == pytest.approx(rq.ramp_cost_polar(16, 8, 0.9, 0.3), rel=2e-3)
