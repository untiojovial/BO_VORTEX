import numpy as np
import pytest

from bovortex import acquisition as aq, evaluation as ev, fields, lattice, policy as pl, posterior as po, transport as tr

LAT = lattice.build_lattice(1 / 12)
W = LAT.weight / np.pi


def test_mixture_update_matches_bayes_and_martingale():
    f = [fields.binary_defect(s, 0.8, 5) for s in (-1, 1)]
    post = po.FiniteMixture(f)
    p2 = post.updated(1.0, 0.0, 1.3, 0.5)
    c = 0.8 * np.tanh(5)
    assert 2 * p2.w[1] - 1 == pytest.approx(np.tanh(c * 0.3 / 0.25))
    V, pr = post.fantasies(1.0, 0.0, 0.5)
    assert pr @ V == pytest.approx(post.w, abs=1e-8)


def test_fantasy_quadrature_keeps_martingale_and_converges():
    """Con ruido pequeño Gauss-Hermite por componente fallaba aquí (invalidó un piloto)."""
    rng = np.random.default_rng(4)
    fam = [fields.with_amplitude(fields.vortex_phase_field([0.1], [1]), fields.random_log_amplitude(rng, 1.0))
           for _ in range(8)]
    for sigma in (0.05, 0.2, 1.0):
        post = po.FiniteMixture(fam, rng.normal(size=8))
        u = float(np.angle(0.6 - 0.1))
        V, pr = post.fantasies(0.6, u, sigma)
        assert pr.sum() == pytest.approx(1, abs=1e-7) and pr @ V == pytest.approx(post.w, abs=1e-7)
        A = rng.random((5, 8))
        a, b = (aq.kg_library_mixture(A, post, [(0.6, u)], sigma, s)[0] for s in (1.0, 0.05))
        assert a == pytest.approx(b, abs=2e-3)


def test_gp_beta_matches_refit():
    rng = np.random.default_rng(0)
    g = po.VectorGP()
    for _ in range(5):
        g = g.updated(rng.uniform(-.6, .6) + 1j * rng.uniform(-.6, .6), rng.uniform(0, 6), rng.normal())
    zq, uq = np.array([0.2 + 0.1j]), np.array([0.7])
    B, v = g.beta(LAT.z, zq, uq)
    m0 = g.mean(zq)[0]
    y = po.reading_mean(m0, 0.7) + 1.37 * np.sqrt(v[0] + g.sigma**2)
    assert np.allclose(g.updated(zq[0], 0.7, y).mean(LAT.z), g.mean(LAT.z) + 1.37 * B[:, 0], atol=1e-9)


def test_pointwise_kg_vanishes_with_known_phase():
    """La paradoja: fase conocida => KG puntual nulo en toda consulta, KG acoplado positivo."""
    f = [fields.binary_defect(s, 0.9, 8) for s in (-1, 1)]
    post = po.FiniteMixture(f)
    M = np.array([g(LAT.z) for g in f])
    lib = aq.PolicyLibrary(LAT, 10)
    for g, s in ((f[0], 1), (f[1], -1)):
        lib.solve(g(LAT.z), paths=[np.array([0, s * 0.5, s], complex)])
    A = (lib.functionals() @ M.T).real
    menu = [(1.0, 0.0), (0.5 + 0.5j, np.pi / 4), (1j, np.pi / 2)]
    kg = aq.kg_library_mixture(A, post, menu, 0.25) - (A @ post.w).max()
    for z, u in menu:
        V, pr = post.fantasies(z, u, 0.25)
        assert pr @ (np.abs(V @ M) @ W) == pytest.approx(np.abs(post.w @ M) @ W, abs=1e-7)
    assert kg[0] > 0.03 and kg[0] == max(kg)
    assert kg[2] == pytest.approx(0, abs=1e-7)        # en x=0 no se aprende nada


def test_library_kg_nonnegative_and_quadrature_doubling():
    rng = np.random.default_rng(2)
    g = po.VectorGP()
    for _ in range(6):
        g = g.updated(rng.uniform(-.6, .6) + 1j * rng.uniform(-.6, .6), rng.uniform(0, 6), rng.normal())
    zq = 0.8 * np.sqrt(rng.random(10)) * np.exp(2j * np.pi * rng.random(10))
    m, (B, _) = g.mean(LAT.z), g.beta(LAT.z, zq, np.zeros(10))
    lib = aq.PolicyLibrary(LAT, 8)
    lib.solve(m, paths=[])
    for q in range(4):
        lib.solve(m + B[:, q])
    a, b = aq.kg_library_gp(lib, m, B, 24), aq.kg_library_gp(lib, m, B, 48)
    assert a.min() > -1e-9 and np.allclose(a, b, atol=2e-5)
    p = aq.pointwise_kg(W, m, B)
    assert p.min() > -1e-9 and np.allclose(p, aq.pointwise_kg(W, m, B, 20), atol=2e-5)


def test_fast_proxy_tracks_accurate_transport():
    G, Gf = tr.TransportGraph(0.07, 3), tr.TransportGraph(0.03, 5)
    L = lattice.build_lattice(1 / 18)
    e = []
    for s in range(5):
        rng = np.random.default_rng(s)
        z, q = fields.random_zeros(rng, 2, 1)
        f = fields.with_amplitude(fields.vortex_phase_field(z, q), fields.random_log_amplitude(rng))
        ref = 2 * np.pi * Gf.solve(tr.weight_finite(f, 16), z, q).value
        e.append(aq.TransportProxy(L, G, 16).cost(f(L.z)) / ref - 1)
    assert np.abs(e).max() < 0.05
