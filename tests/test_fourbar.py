import math

import numpy as np
import pytest

from linkagekit import AssemblyError, FourBar

DEG = math.pi / 180


def loop_error(fb, s):
    """Residual of the vector loop O2 + a + b - c - O4 (should be ~0)."""
    return abs(s.B - (fb.O4 + fb.c * complex(math.cos(s.theta4), math.sin(s.theta4))))


@pytest.mark.parametrize("branch", ["open", "crossed"])
@pytest.mark.parametrize("theta1", [0.0, 0.4, -1.2])
def test_loop_closure(branch, theta1):
    fb = FourBar(a=40, b=120, c=80, d=100, theta1=theta1, O2=3 - 2j)
    for t2 in np.linspace(0, 2 * math.pi, 73):
        s = fb.solve(float(t2), branch=branch)
        assert loop_error(fb, s) < 1e-9
        assert abs(abs(s.B - s.A) - fb.b) < 1e-9


def test_norton_example_4_1():
    # Norton, Design of Machinery, Example 4-1: a=40, b=120, c=80, d=100, θ2=40°
    fb = FourBar(a=40, b=120, c=80, d=100)
    s = fb.solve(40 * DEG, branch="open")
    assert math.degrees(s.theta3) == pytest.approx(20.298, abs=1e-3)
    assert math.degrees(s.theta4) == pytest.approx(57.325, abs=1e-3)


def _num_derivs(fb, t2, w2, a2, branch, h=1e-5):
    """Finite-difference ω and α assuming θ2(t) = t2 + w2 t + a2 t²/2."""
    th = lambda t: fb.solve(t2 + w2 * t + 0.5 * a2 * t * t, branch=branch)
    sp, s0, sm = th(h), th(0.0), th(-h)
    d = lambda x, y: math.remainder(x - y, 2 * math.pi)
    w3 = d(sp.theta3, sm.theta3) / (2 * h)
    w4 = d(sp.theta4, sm.theta4) / (2 * h)
    al3 = (d(sp.theta3, s0.theta3) - d(s0.theta3, sm.theta3)) / h**2
    al4 = (d(sp.theta4, s0.theta4) - d(s0.theta4, sm.theta4)) / h**2
    return w3, w4, al3, al4


@pytest.mark.parametrize("branch", ["open", "crossed"])
@pytest.mark.parametrize("t2deg", [10, 75, 140, 220, 300])
def test_velocity_and_acceleration_match_finite_differences(branch, t2deg):
    fb = FourBar(a=2, b=7, c=9, d=6, theta1=0.3)
    w2, a2 = 12.0, -5.0
    s = fb.solve(t2deg * DEG, omega2=w2, alpha2=a2, branch=branch)
    w3, w4, al3, al4 = _num_derivs(fb, t2deg * DEG, w2, a2, branch)
    assert s.omega3 == pytest.approx(w3, rel=1e-5, abs=1e-6)
    assert s.omega4 == pytest.approx(w4, rel=1e-5, abs=1e-6)
    assert s.alpha3 == pytest.approx(al3, rel=1e-3, abs=1e-2)
    assert s.alpha4 == pytest.approx(al4, rel=1e-3, abs=1e-2)


def test_coupler_point_velocity_matches_finite_difference():
    fb = FourBar(a=2, b=7, c=9, d=6, coupler_point=(4.0, 0.6))
    w2, h, t2 = 8.0, 1e-6, 1.1
    s = fb.solve(t2, omega2=w2)
    p = lambda t: fb.solve(t2 + w2 * t).P
    v_num = (p(h) - p(-h)) / (2 * h)
    a_num = (p(h) - 2 * p(0) + p(-h)) / h**2
    assert abs(s.V_P - v_num) < 1e-5
    assert abs(s.A_P - a_num) < 1e-1


@pytest.mark.parametrize(
    "links, kind",
    [
        ((2, 7, 9, 6), "crank-rocker"),      # a shortest
        ((6, 7, 9, 2), "double-crank"),      # ground shortest
        ((7, 2, 9, 6), "double-rocker"),     # coupler shortest
        ((7, 9, 2, 6), "rocker-crank"),      # rocker shortest
        ((7, 9, 5, 4), "triple-rocker"),     # s + l > p + q
        ((2, 5, 4, 3), "change-point"),      # s + l = p + q
    ],
)
def test_grashof(links, kind):
    a, b, c, d = links
    assert FourBar(a=a, b=b, c=c, d=d).grashof() == kind


@pytest.mark.parametrize("branch", ["open", "crossed"])
def test_rocker_limits_match_dense_sweep(branch):
    fb = FourBar(a=2, b=7, c=9, d=6, theta1=0.2)
    lo, hi = fb.rocker_limits(branch)
    sw = fb.sweep(n=20001, branch=branch)
    t4 = np.array([math.remainder(v - fb.theta1, 2 * math.pi) + fb.theta1
                   for v in sw["theta4"]])
    assert lo == pytest.approx(t4.min(), abs=1e-6)
    assert hi == pytest.approx(t4.max(), abs=1e-6)


def test_time_ratio_matches_sweep():
    fb = FourBar(a=2, b=7, c=9, d=6)
    sw = fb.sweep(n=200001, omega2=1.0)
    forward = np.mean(sw["omega4"][:-1] > 0)
    expected = max(forward, 1 - forward) / min(forward, 1 - forward)
    assert fb.time_ratio() == pytest.approx(expected, rel=1e-3)


def test_non_assemblable_raises_and_sweep_gives_nan():
    fb = FourBar(a=7, b=9, c=5, d=4)  # triple-rocker: crank cannot rotate fully
    with pytest.raises(AssemblyError):
        fb.solve(0.0)  # |A-O4| = 3 < b - c = 4
    sw = fb.sweep(n=361)
    assert np.isnan(sw["theta4"]).any()
    assert (~np.isnan(sw["theta4"])).any()


def test_invalid_inputs():
    with pytest.raises(ValueError):
        FourBar(a=0, b=1, c=1, d=1)
    with pytest.raises(ValueError):
        FourBar(a=1, b=2, c=2, d=2).solve(0.0, branch="sideways")
    with pytest.raises(ValueError):
        FourBar(a=6, b=7, c=9, d=2).rocker_limits()


def test_transmission_angle_range():
    fb = FourBar(a=2, b=7, c=9, d=6)
    sw = fb.sweep()
    mu = sw["transmission_angle"]
    assert np.all((mu >= 0) & (mu <= math.pi / 2 + 1e-12))
