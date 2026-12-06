"""Kinematic analysis of the planar four-bar linkage.

Notation (Norton, *Design of Machinery*):

* ``d`` -- ground link (link 1), from pivot O2 to pivot O4
* ``a`` -- input crank (link 2), pivoted at O2
* ``b`` -- coupler (link 3)
* ``c`` -- output rocker (link 4), pivoted at O4

The vector loop is ``a·e^{iθ2} + b·e^{iθ3} − c·e^{iθ4} − d·e^{iθ1} = 0``.
All angles are in radians, measured counter-clockwise from the global x-axis.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Literal

import numpy as np

Branch = Literal["open", "crossed"]

__all__ = ["FourBar", "LinkageState", "AssemblyError", "Branch"]


class AssemblyError(ValueError):
    """Raised when the linkage cannot be assembled at the requested input angle."""


@dataclass(frozen=True)
class LinkageState:
    """Position, velocity and acceleration of every link at one input angle."""

    theta2: float
    theta3: float
    theta4: float
    omega2: float
    omega3: float
    omega4: float
    alpha2: float
    alpha3: float
    alpha4: float
    #: Joint positions as complex numbers (x + iy).
    A: complex
    B: complex
    #: Coupler point position, velocity and acceleration (complex).
    P: complex
    V_P: complex
    A_P: complex

    @property
    def transmission_angle(self) -> float:
        """Transmission angle μ in radians, folded into [0, π/2]."""
        mu = abs(self.theta3 - self.theta4) % math.pi
        return min(mu, math.pi - mu)


@dataclass(frozen=True)
class FourBar:
    """A planar four-bar linkage.

    Parameters
    ----------
    a, b, c, d:
        Lengths of the crank, coupler, rocker and ground link (any consistent unit).
    theta1:
        Angle of the ground link O2→O4 (rad). Default 0 (ground along +x).
    O2:
        Position of the crank pivot (complex, default origin).
    coupler_point:
        Optional ``(p, delta)``: distance from joint A and angle (rad) relative to
        the coupler line A→B, defining a point P rigidly attached to the coupler.
    """

    a: float
    b: float
    c: float
    d: float
    theta1: float = 0.0
    O2: complex = 0j
    coupler_point: tuple[float, float] | None = field(default=None)

    def __post_init__(self) -> None:
        for name in ("a", "b", "c", "d"):
            if getattr(self, name) <= 0:
                raise ValueError(f"link length {name!r} must be positive")

    # ------------------------------------------------------------------ geometry
    @property
    def O4(self) -> complex:
        return self.O2 + self.d * complex(math.cos(self.theta1), math.sin(self.theta1))

    def grashof(self) -> str:
        """Classify the linkage by the Grashof condition.

        Returns one of ``"crank-rocker"``, ``"double-crank"``, ``"rocker-crank"``,
        ``"double-rocker"`` (Grashof, coupler shortest), ``"change-point"`` or
        ``"triple-rocker"`` (non-Grashof).
        """
        links = {"d": self.d, "a": self.a, "b": self.b, "c": self.c}
        s_name = min(links, key=links.get)
        s, l = min(links.values()), max(links.values())
        p_q = sum(links.values()) - s - l
        tol = 1e-12 * l
        if abs((s + l) - p_q) <= tol:
            return "change-point"
        if s + l > p_q:
            return "triple-rocker"
        return {
            "d": "double-crank",
            "a": "crank-rocker",
            "c": "rocker-crank",
            "b": "double-rocker",
        }[s_name]

    # ------------------------------------------------------------------ position
    def _position_local(self, t2: float, branch: Branch) -> tuple[float, float]:
        """θ3, θ4 with the ground link along +x (Freudenstein closed form)."""
        a, b, c, d = self.a, self.b, self.c, self.d
        K1, K2 = d / a, d / c
        K3 = (a * a - b * b + c * c + d * d) / (2 * a * c)
        K4 = d / b
        K5 = (c * c - d * d - a * a - b * b) / (2 * a * b)
        cos2, sin2 = math.cos(t2), math.sin(t2)

        A = cos2 - K1 - K2 * cos2 + K3
        B = -2 * sin2
        C = K1 - (K2 + 1) * cos2 + K3
        D = cos2 - K1 + K4 * cos2 + K5
        E = -2 * sin2
        F = K1 + (K4 - 1) * cos2 + K5

        disc4 = B * B - 4 * A * C
        disc3 = E * E - 4 * D * F
        scale = max(1.0, abs(B * B), abs(4 * A * C))
        if disc4 < -1e-12 * scale or disc3 < -1e-12 * scale:
            raise AssemblyError(
                f"linkage cannot be assembled at theta2 = {math.degrees(t2):.3f} deg"
            )
        r4, r3 = math.sqrt(max(disc4, 0.0)), math.sqrt(max(disc3, 0.0))
        sign = -1.0 if branch == "open" else 1.0
        t4 = 2 * math.atan2(-B + sign * r4, 2 * A)
        t3 = 2 * math.atan2(-E + sign * r3, 2 * D)
        return t3, t4

    # ------------------------------------------------------------------ solve
    def solve(
        self,
        theta2: float,
        omega2: float = 0.0,
        alpha2: float = 0.0,
        branch: Branch = "open",
    ) -> LinkageState:
        """Full kinematic solution at crank angle ``theta2`` (rad, global frame).

        ``omega2`` (rad/s) and ``alpha2`` (rad/s²) are the crank's angular
        velocity and acceleration.
        """
        if branch not in ("open", "crossed"):
            raise ValueError("branch must be 'open' or 'crossed'")
        a, b, c = self.a, self.b, self.c
        t3l, t4l = self._position_local(theta2 - self.theta1, branch)
        t2 = theta2
        tau = 2 * math.pi
        t3 = math.remainder(t3l + self.theta1, tau)  # wrapped to (-pi, pi]
        t4 = math.remainder(t4l + self.theta1, tau)

        # Velocity: differentiate the loop and solve the 2x2 linear system
        #   b·ω3·[−sinθ3, cosθ3] − c·ω4·[−sinθ4, cosθ4] = −a·ω2·[−sinθ2, cosθ2]
        M = np.array(
            [[-b * math.sin(t3), c * math.sin(t4)], [b * math.cos(t3), -c * math.cos(t4)]]
        )
        if abs(np.linalg.det(M)) < 1e-12 * b * c:
            raise AssemblyError(
                f"toggle position at theta2 = {math.degrees(theta2):.3f} deg "
                "(coupler and rocker collinear)"
            )
        rhs_v = np.array([a * omega2 * math.sin(t2), -a * omega2 * math.cos(t2)])
        w3, w4 = np.linalg.solve(M, rhs_v)

        # Acceleration: second derivative, same coefficient matrix
        rhs_a = np.array(
            [
                a * alpha2 * math.sin(t2) + a * omega2**2 * math.cos(t2)
                + b * w3**2 * math.cos(t3) - c * w4**2 * math.cos(t4),
                -a * alpha2 * math.cos(t2) + a * omega2**2 * math.sin(t2)
                + b * w3**2 * math.sin(t3) - c * w4**2 * math.sin(t4),
            ]
        )
        al3, al4 = np.linalg.solve(M, rhs_a)

        e2 = complex(math.cos(t2), math.sin(t2))
        A_pt = self.O2 + a * e2
        B_pt = A_pt + b * complex(math.cos(t3), math.sin(t3))

        # Coupler point
        if self.coupler_point is None:  # default: P coincides with joint B
            p, delta = b, 0.0
        else:
            p, delta = self.coupler_point
        ep = complex(math.cos(t3 + delta), math.sin(t3 + delta))
        P = A_pt + p * ep
        VA = 1j * a * omega2 * e2
        AA = (1j * alpha2 - omega2**2) * a * e2
        VP = VA + 1j * p * w3 * ep
        AP = AA + (1j * al3 - w3**2) * p * ep

        return LinkageState(
            theta2=t2, theta3=t3, theta4=t4,
            omega2=omega2, omega3=float(w3), omega4=float(w4),
            alpha2=alpha2, alpha3=float(al3), alpha4=float(al4),
            A=A_pt, B=B_pt, P=P, V_P=VP, A_P=AP,
        )

    # ------------------------------------------------------------------ sweep
    def sweep(
        self,
        n: int = 361,
        omega2: float = 1.0,
        alpha2: float = 0.0,
        branch: Branch = "open",
        start: float = 0.0,
        stop: float = 2 * math.pi,
    ) -> dict[str, np.ndarray]:
        """Solve over a range of crank angles.

        Angles where the linkage cannot be assembled are returned as ``nan``.
        Returns a dict of NumPy arrays keyed by ``theta2``, ``theta3``,
        ``theta4``, ``omega3``, ``omega4``, ``alpha3``, ``alpha4``,
        ``transmission_angle``, ``Px``, ``Py``.
        """
        keys = ("theta3", "theta4", "omega3", "omega4", "alpha3", "alpha4",
                "transmission_angle", "Px", "Py")
        t2s = np.linspace(start, stop, n)
        out = {k: np.full(n, np.nan) for k in keys}
        for i, t2 in enumerate(t2s):
            try:
                s = self.solve(float(t2), omega2, alpha2, branch)
            except AssemblyError:
                continue
            out["theta3"][i], out["theta4"][i] = s.theta3, s.theta4
            out["omega3"][i], out["omega4"][i] = s.omega3, s.omega4
            out["alpha3"][i], out["alpha4"][i] = s.alpha3, s.alpha4
            out["transmission_angle"][i] = s.transmission_angle
            out["Px"][i], out["Py"][i] = s.P.real, s.P.imag
        out["theta2"] = t2s
        return out

    # ------------------------------------------------------------------ crank-rocker helpers
    def _require_crank_rocker(self, what: str) -> None:
        if self.grashof() != "crank-rocker":
            raise ValueError(f"{what} requires a crank-rocker linkage (got {self.grashof()})")

    def toggle_positions(self, branch: Branch = "open") -> dict[str, tuple[float, float]]:
        """Crank and rocker angles at the two toggle (dead-centre) positions.

        Returns ``{"extended": (theta2, theta4), "folded": (theta2, theta4)}``
        in rad, where *extended* means crank and coupler point the same way
        (|O2B| = a + b) and *folded* means they overlap (|O2B| = b - a).
        """
        self._require_crank_rocker("toggle_positions()")
        a, b, c, d = self.a, self.b, self.c, self.d
        result: dict[str, tuple[float, float]] = {}
        for name, r, offset in (("extended", b + a, 0.0), ("folded", b - a, math.pi)):
            cos_p = (r * r + d * d - c * c) / (2 * r * d)
            phi = math.acos(max(-1.0, min(1.0, cos_p)))
            best = None
            for sgn in (1.0, -1.0):
                t2 = self.theta1 + sgn * phi + offset
                s = self.solve(t2, branch=branch)
                err = abs(abs(s.B - self.O2) - r)
                if best is None or err < best[0]:
                    best = (err, t2 % (2 * math.pi), s.theta4)
            result[name] = (best[1], best[2])
        return result

    def rocker_limits(self, branch: Branch = "open") -> tuple[float, float]:
        """Extreme rocker angles ``(theta4_min, theta4_max)`` in rad for a crank-rocker."""
        tp = self.toggle_positions(branch)
        t4 = sorted(math.remainder(v[1] - self.theta1, 2 * math.pi) + self.theta1
                    for v in tp.values())
        return t4[0], t4[1]

    def rocker_sweep(self, branch: Branch = "open") -> float:
        """Total rocker swing angle (rad) of a crank-rocker."""
        lo, hi = self.rocker_limits(branch)
        return hi - lo

    def time_ratio(self, branch: Branch = "open") -> float:
        """Time ratio (slow stroke / fast stroke) of a crank-rocker at constant crank speed."""
        tp = self.toggle_positions(branch)
        alpha = (tp["folded"][0] - tp["extended"][0]) % (2 * math.pi)
        beta = 2 * math.pi - alpha
        return max(alpha, beta) / min(alpha, beta)
