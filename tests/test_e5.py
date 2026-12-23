"""Piezas de E5: espejo de actuadores, despliegue y KG con biblioteca persistente."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "experiments"))
import e2
import e5
from bovortex import fields, lattice, policy as pl, posterior as po, transport as tr

LR = lattice.build_lattice(1 / 12)
G = tr.TransportGraph(0.1, 3)


def test_mirror_follows_gentle_phase_and_loses_on_a_vortex():
    M = e5.Mirror(10.0, 0.15)
    A, W = M.basis(LR.z), LR.weight / np.pi
    th = 1.5 * LR.z.real + 0.7 * LR.z.imag ** 2
    m = (1 + 0.2 * LR.z.real) * np.exp(1j * th)
    u = A @ M.fit(LR, m, [th])
    assert 1 - W @ (m * np.exp(-1j * u)).real / (W @ np.abs(m)) < 2e-3
    v = fields.vortex_phase_field([0.1], [1])(LR.z)
    p = e5.deploy(LR, G, v, 10.0)
    uv = A @ M.fit(LR, v, [p.u])
    assert 1 - W @ (v * np.exp(-1j * uv)).real / (W @ np.abs(v)) > 0.02


def test_mirror_gradient_matches_finite_differences(monkeypatch):
    M, seen = e5.Mirror(8.0, 0.15), {}
    monkeypatch.setattr(e5, "minimize", lambda f, c0, **k: seen.update(f=f, c=c0) or type("R", (), dict(fun=0, x=c0)))
    m = fields.vortex_phase_field([0.2, -0.3j], [1, -1])(LR.z)
    M.fit(LR, m, [LR.x])
    f, c = seen["f"], seen["c"]
    e = np.random.default_rng(0).normal(size=c.size) * 1e-5
    assert f(c + e)[0] - f(c - e)[0] == pytest.approx(2 * f(c)[1] @ e, rel=1e-5)


def test_deploy_is_feasible_and_close_to_global_optimum():
    rng = np.random.default_rng(2)
    for K in (5.0, 10.0, 20.0):
        m = e2.rff(rng, 0.3)(LR.z)
        a, b = e5.deploy(LR, G, m, K), e5.deploy(LR, G, m, K, mincut=True)
        assert a.max_gradient <= K * (1 + 1e-9)
        P = LR.weight @ np.abs(m) / np.pi
        assert pl.nodal_cost(LR, m, a.u) - pl.nodal_cost(LR, m, b.u) < 0.03 * P


def test_persistent_library_stays_feasible_bounded_and_nonnegative():
    la, K = lattice.build_lattice(1 / 10), 10.0
    cp, gp = e5.Coupled(la, G, K, 12, 2), po.VectorGP(0.3, 1.0, 0.3)
    zq, uq = e2.menu_of(8)
    rng = np.random.default_rng(0)
    for i in range(5):
        s = cp.scores(gp, zq, uq)
        assert np.all(s > -1e-6)
        q = int(np.argmax(s))
        gp = gp.updated(zq[q], uq[q], rng.normal())
    assert len(cp.lib.U) <= 12 + 1 + 2 * 4
    assert max(la.grad_norm(u).max() for u in cp.lib.U) <= K * (1 + 1e-9)
