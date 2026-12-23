import numpy as np
import pytest

from bovortex import fields, reconstruct as rc, turbulence as tb

CAM = rc.Camera(1 / 16)


def jumps(phi):
    d = CAM.D @ phi
    return np.rint((d - rc.wrap(d)) / rc.TAU)


def test_curl_counts_each_vortex_once_and_outer_node_balances():
    f = fields.vortex_phase_field([0.31, -0.42 + 0.1j], [1, -1])(CAM.z)
    r = np.rint(CAM.Curl @ rc.wrap(CAM.D @ np.angle(f)) / rc.TAU).astype(int)
    assert sorted(r[:-1][r[:-1] != 0]) == [-1, 1] and r[-1] == 0
    f = fields.vortex_phase_field([0.31], [1])(CAM.z)
    r = np.rint(CAM.Curl @ rc.wrap(CAM.D @ np.angle(f)) / rc.TAU).astype(int)
    assert np.abs(r[:-1]).sum() == 1 and r.sum() == 0


def test_all_unwrappers_agree_without_vortices():
    th = 9 * CAM.x + 4 * CAM.y**2
    F = (1 + 0.3 * CAM.x) * np.exp(1j * th)
    w = np.abs(F)
    for phi in (rc.least_squares(CAM, F), rc.least_squares(CAM, F, w), rc.lspv(CAM, F), rc.min_cost_flow_phase(CAM, F, w)):
        d = phi - th
        assert np.ptp(d) < 1e-5


def test_flow_phase_is_congruent_and_never_longer_than_lspv():
    for s in range(6):
        rng = np.random.default_rng(s)
        F = fields.with_amplitude(fields.vortex_phase_field(*fields.random_zeros(rng, 3, 2, sep=0.2)), fields.random_log_amplitude(rng))(CAM.z)
        w = np.abs(F)
        phi = rc.min_cost_flow_phase(CAM, F, w)
        assert np.max(np.abs(rc.wrap(phi - np.angle(F)))) < 1e-8
        assert rc.cut_length(CAM, phi, w) <= rc.cut_length(CAM, rc.lspv(CAM, F, 32, w), w) + 1e-6


def test_flow_cut_goes_through_the_dark_side():
    F0 = fields.vortex_phase_field([0.02 + 0.03j], [1])(CAM.z)
    for sgn in (1, -1):
        w = np.exp(2.5 * sgn * CAM.x)
        k = jumps(rc.min_cost_flow_phase(CAM, F0 / np.abs(F0) * w, w))
        assert np.mean(CAM.x[CAM.i[k != 0]]) * sgn < -0.2


def test_ascent_is_monotone_and_optimum_not_worse():
    rng = np.random.default_rng(1)
    F = fields.vortex_phase_field(*fields.random_zeros(rng, 2, 2, sep=0.2))(CAM.z)
    A = rc.Facesheet(0.25).basis(CAM.z)
    c = rc.fit(A, rc.least_squares(CAM, F), np.ones(CAM.n))
    e = [rc.efficiency(F, A @ rc.ascend(A, F, c, n)) for n in (0, 1, 3, 10, 40)]
    assert np.all(np.diff(e) >= -1e-9)
    assert rc.efficiency(F, A @ rc.optimise(A, F, [c])) >= e[-1] - 1e-3


def test_weak_turbulence_matches_rytov_and_kolmogorov():
    dx, r0 = 2.4 / 128, 0.4
    o = []
    for s in range(40):
        p = tb.kolmogorov_screen(np.random.default_rng(s), 128, dx, r0)
        o.append([np.mean([np.mean((q[r:] - q[:-r]) ** 2) for q in (p.real, p.imag)]) / (6.88 * (r * dx / r0) ** (5 / 3)) for r in (8, 16)])
    assert np.mean(o, 0) == pytest.approx([1, 1], abs=0.12)
    v = []
    for s in range(12):
        x, U = tb.pupil_field(np.random.default_rng([7, s]), 0.02, 8)
        m = np.hypot(*np.meshgrid(x, x)) < 1
        v.append(np.log(np.abs(U[m])).var())
    assert np.mean(v) == pytest.approx(0.02, rel=0.2)


def test_without_vortices_every_method_gives_the_same_mirror():
    F = np.exp(1j * (25 + 5 * CAM.x + 3 * CAM.y**2))
    A = rc.Facesheet(0.25).basis(CAM.z)
    one = np.ones(CAM.n)
    e = [rc.efficiency(F, A @ rc.fit(A, p + s, one)) for s in (0, 40) for p in (rc.least_squares(CAM, F), rc.lspv(CAM, F), rc.min_cost_flow_phase(CAM, F, one))]
    assert np.ptp(e) < 1e-6 and e[0] > 0.99


def test_wide_domain_conserves_mean_intensity_in_strong_turbulence():
    """Con un dominio de 2,4 radios la energía que sale vuelve a entrar y la media sube a 1,1."""
    v = []
    for s in range(30):
        x, U = tb.pupil_field(np.random.default_rng([8, s]), 0.6, 8)
        v.append(np.mean(np.abs(U[np.hypot(*np.meshgrid(x, x)) < 1]) ** 2))
    assert abs(np.mean(v) - 1) < 3 * np.std(v, ddof=1) / 30**0.5 and np.std(v) / 30**0.5 < 0.05
