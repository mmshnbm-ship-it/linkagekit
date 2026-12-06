"""Matplotlib helpers for drawing and animating four-bar linkages.

Requires the optional dependency ``matplotlib`` (``pip install linkagekit[plot]``).
"""

from __future__ import annotations

import math

import numpy as np

from .fourbar import AssemblyError, Branch, FourBar


def _plt():
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover
        raise ImportError(
            "plotting needs matplotlib: pip install 'linkagekit[plot]'"
        ) from exc
    return plt


def plot_linkage(fb: FourBar, theta2: float, branch: Branch = "open", ax=None,
                 show_path: bool = True):
    """Draw the linkage at crank angle ``theta2`` (rad). Returns the Axes."""
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 5))
    s = fb.solve(theta2, branch=branch)
    O2, O4 = fb.O2, fb.O4
    if show_path:
        sw = fb.sweep(n=361, branch=branch)
        ax.plot(sw["Px"], sw["Py"], ":", color="0.6", lw=1, label="coupler path")
    pts = [O2, s.A, s.B, O4]
    ax.plot([p.real for p in pts], [p.imag for p in pts], "-o", lw=3, color="#1f4e79")
    ax.plot([O2.real, O4.real], [O2.imag, O4.imag], "--", color="0.3", lw=1)
    if fb.coupler_point is not None:
        tri = [s.A, s.P, s.B]
        ax.fill([p.real for p in tri], [p.imag for p in tri], alpha=0.25, color="#c0504d")
        ax.plot(s.P.real, s.P.imag, "o", color="#c0504d")
    for p, lbl in ((O2, "O2"), (O4, "O4"), (s.A, "A"), (s.B, "B")):
        ax.annotate(lbl, (p.real, p.imag), textcoords="offset points", xytext=(5, 5))
    ax.set_aspect("equal")
    ax.set_title(f"θ2 = {math.degrees(theta2):.1f}°   μ = {math.degrees(s.transmission_angle):.1f}°")
    ax.grid(True, alpha=0.3)
    return ax


def plot_sweep(fb: FourBar, omega2: float = 1.0, alpha2: float = 0.0,
               branch: Branch = "open", n: int = 361):
    """Plot θ3, θ4, ω3, ω4, α3, α4 and transmission angle over one crank turn.

    Returns the Figure.
    """
    plt = _plt()
    sw = fb.sweep(n=n, omega2=omega2, alpha2=alpha2, branch=branch)
    x = np.degrees(sw["theta2"])
    fig, axs = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    axs[0, 0].plot(x, np.degrees(np.unwrap(sw["theta3"])), label="θ3")
    axs[0, 0].plot(x, np.degrees(np.unwrap(sw["theta4"])), label="θ4")
    axs[0, 0].set_ylabel("angle [deg]")
    axs[0, 1].plot(x, sw["omega3"], label="ω3")
    axs[0, 1].plot(x, sw["omega4"], label="ω4")
    axs[0, 1].set_ylabel("angular velocity [rad/s]")
    axs[1, 0].plot(x, sw["alpha3"], label="α3")
    axs[1, 0].plot(x, sw["alpha4"], label="α4")
    axs[1, 0].set_ylabel("angular acceleration [rad/s²]")
    axs[1, 1].plot(x, np.degrees(sw["transmission_angle"]), color="C2", label="μ")
    axs[1, 1].axhline(40, ls="--", color="0.5", lw=1, label="40° guideline")
    axs[1, 1].set_ylabel("transmission angle [deg]")
    for ax in axs.flat:
        ax.grid(True, alpha=0.3)
        ax.legend()
    for ax in axs[1]:
        ax.set_xlabel("crank angle θ2 [deg]")
    fig.suptitle(f"Four-bar kinematics ({fb.grashof()}, ω2 = {omega2:g} rad/s)")
    fig.tight_layout()
    return fig


def animate(fb: FourBar, branch: Branch = "open", frames: int = 120, interval: int = 30):
    """Return a ``matplotlib.animation.FuncAnimation`` of one crank revolution.

    Save it with ``anim.save("linkage.gif", writer="pillow")``.
    """
    plt = _plt()
    from matplotlib.animation import FuncAnimation

    sw = fb.sweep(n=361, branch=branch)
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.plot(sw["Px"], sw["Py"], ":", color="0.6", lw=1)
    (line,) = ax.plot([], [], "-o", lw=3, color="#1f4e79")
    (pt,) = ax.plot([], [], "o", color="#c0504d")
    xs = [fb.O2.real, fb.O4.real, *sw["Px"][~np.isnan(sw["Px"])]]
    ys = [fb.O2.imag, fb.O4.imag, *sw["Py"][~np.isnan(sw["Py"])]]
    span = max(fb.a, fb.b, fb.c, fb.d)
    ax.set_xlim(min(xs) - 0.3 * span, max(xs) + 0.3 * span)
    ax.set_ylim(min(ys) - 0.6 * span, max(ys) + 0.6 * span)
    ax.set_aspect("equal")
    ax.grid(True, alpha=0.3)
    angles = np.linspace(0, 2 * math.pi, frames, endpoint=False)

    def update(i):
        try:
            s = fb.solve(float(angles[i]), branch=branch)
        except AssemblyError:
            return line, pt
        pts = [fb.O2, s.A, s.B, fb.O4]
        line.set_data([p.real for p in pts], [p.imag for p in pts])
        pt.set_data([s.P.real], [s.P.imag])
        return line, pt

    return FuncAnimation(fig, update, frames=frames, interval=interval, blit=True)
