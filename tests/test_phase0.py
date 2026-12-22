"""Fase 0: verificación de las fórmulas de las secciones 2 y 3."""
import itertools

import mpmath as mp
import numpy as np
import pytest

from bovortex import analytic as an
from bovortex import ramp_quadrature as rq

GRID = list(itertools.product([4, 8, 16, 32], [2, 8, 20], [0.3, 0.7, 0.99]))


@pytest.fixture(autouse=True)
def _dps():
    with mp.workdps(40):
        yield


def test_witness_numbers():
    w = an.Witness()
    assert float(an.error_probability(20, "0.99", "0.25")) == pytest.approx(0.000037475, abs=5e-10)
    assert float(an.lower_bound_no_data(16)) == pytest.approx(0.05607090, abs=5e-9)
    assert float(an.scaled_upper_correct(16, 20, "0.99")) == pytest.approx(0.02725259, abs=5e-9)
    assert float(an.scaled_upper_wrong(16, "0.99")) == pytest.approx(2.23241914, abs=5e-9)
    assert float(an.upper_bound_one_query(w)) == pytest.approx(0.00170845, abs=5e-9)
    assert float(an.guaranteed_reduction(w)) > 0.9695
    assert float(an.guaranteed_reduction(w, "0.001")) == pytest.approx(0.95168, abs=5e-6)
    assert float(an.guaranteed_reduction(w, "0.01")) == pytest.approx(0.7894, abs=5e-5)


@pytest.mark.parametrize("K", [1, 4, 16, 64])
def test_lower_bound_closed_form(K):
    q = 2 * mp.quad(lambda r: r**2 / (1 + K * r), [0, mp.mpf(1) / K, 1])
    assert abs(q - an.lower_bound_no_data(K)) < mp.mpf(10) ** -30


def test_auxiliary_integrals():
    assert mp.almosteq(mp.quad(lambda t: 1 - mp.tanh(t), [0, 1, 5, 20, 60]), mp.log(2), 1e-25)
    assert mp.almosteq(mp.quad(lambda t: t * (1 - mp.tanh(t)), [0, 1, 5, 20, 60]), mp.pi**2 / 24, 1e-25)
    assert mp.almosteq(mp.quad(lambda t: t * (1 + mp.cos(t)), [0, mp.pi]), mp.pi**2 / 2 - 2, 1e-25)
    # c = (2/pi)(pi^2/2-2)
    assert mp.almosteq(2 / mp.pi * (mp.pi**2 / 2 - 2), mp.pi - 4 / mp.pi, 1e-30)


@pytest.mark.parametrize("K,b,eta", GRID)
def test_ramp_between_bounds(K, b, eta):
    good = rq.ramp_cost_polar(K, b, eta, 1)   # signo correcto: amplitud baja a la izquierda
    bad = rq.ramp_cost_polar(K, b, eta, -1)
    mid = rq.ramp_cost_polar(K, b, eta, 0)
    assert K * good <= float(an.scaled_upper_correct(K, b, eta))
    assert K * bad <= float(an.scaled_upper_wrong(K, eta))
    assert good >= rq.circulation_lower_bound(K, b, eta, 1)
    assert mid >= float(an.lower_bound_no_data(K))
    assert mid == pytest.approx((good + bad) / 2, rel=1e-10)  # linealidad en t


@pytest.mark.parametrize("K,b,eta", [(4, 2, 0.3), (16, 20, 0.99), (32, 8, 0.7)])
def test_quadrature_converged_and_independent(K, b, eta):
    a, c = rq.ramp_cost_polar(K, b, eta, 1, n=16), rq.ramp_cost_polar(K, b, eta, 1, n=32)
    assert a == pytest.approx(c, rel=1e-9)
    plus = rq.ramp_cost_cartesian(K, b, eta, 1, side=+1)
    minus = rq.ramp_cost_cartesian(K, b, eta, -1, side=-1)
    assert plus == pytest.approx(c, rel=2e-3)
    assert plus == pytest.approx(minus, rel=1e-10)  # reflexión


@pytest.mark.parametrize("K", [1.0, 4.0, 16.0, 32.0])
def test_policy_lipschitz_and_continuous(K):
    rng = np.random.default_rng(0)
    n = 400_000
    z = np.sqrt(rng.random(n)) * np.exp(2j * np.pi * rng.random(n))
    step = 10 ** rng.uniform(-7, 0, n) * np.exp(2j * np.pi * rng.random(n))
    w = z + step
    ok = np.abs(w) <= 1
    z, w = z[ok], w[ok]
    # sobremuestrear los dos semiejes y el origen
    for f in (rq.policy_plus, rq.policy_minus):
        d = np.abs(f(z.real, z.imag, K) - f(w.real, w.imag, K))
        assert np.all(d <= K * np.abs(z - w) * (1 + 1e-9) + 1e-12)
        for x0 in (-0.7, 0.0, 0.7):
            a, c = f(np.array([x0]), np.array([1e-9]), K), f(np.array([x0]), np.array([-1e-9]), K)
            assert abs(a - c)[0] < 1e-6
    # cerca del origen u_+ = K y
    eps = 0.3 / K * z[:1000]
    assert np.allclose(rq.policy_plus(eps.real, eps.imag, K), K * eps.imag, atol=1e-12)


def test_polar_query_dominates():
    x = np.linspace(-1, 1, 401)
    X, Y = np.meshgrid(x, x)
    m = X**2 + Y**2 <= 1
    coef = np.hypot(X, Y)[m] * np.abs(np.tanh(20 * X[m]))  # acción alineada, la mejor en cada z
    assert coef.max() <= np.tanh(20) + 1e-15
