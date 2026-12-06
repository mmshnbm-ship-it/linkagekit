"""Command-line interface: ``linkagekit analyze ...``."""

from __future__ import annotations

import argparse
import csv
import math
import sys

import numpy as np

from . import __version__
from .fourbar import FourBar


def _rpm_to_rad_s(rpm: float) -> float:
    return rpm * 2 * math.pi / 60


def analyze(args: argparse.Namespace) -> int:
    fb = FourBar(a=args.a, b=args.b, c=args.c, d=args.d,
                 theta1=math.radians(args.ground_angle))
    omega2 = _rpm_to_rad_s(args.rpm)
    kind = fb.grashof()
    print(f"Four-bar linkage  a={fb.a:g}  b={fb.b:g}  c={fb.c:g}  d={fb.d:g}")
    print(f"Grashof class      : {kind}")
    print(f"Crank speed        : {args.rpm:g} rpm = {omega2:.4f} rad/s")

    sw = fb.sweep(n=args.steps, omega2=omega2, branch=args.branch)
    ok = ~np.isnan(sw["theta4"])
    if not ok.any():
        print("The linkage cannot be assembled at any crank angle.", file=sys.stderr)
        return 1
    if not ok.all():
        print(f"Assemblable over   : {ok.mean() * 100:.1f}% of the crank turn")

    if kind == "crank-rocker":
        lo, hi = fb.rocker_limits(args.branch)
        print(f"Rocker range       : {math.degrees(lo):.2f}° to {math.degrees(hi):.2f}°")
        print(f"Rocker swing angle : {math.degrees(hi - lo):.2f}°")
        print(f"Time ratio         : {fb.time_ratio(args.branch):.4f}")

    mu = np.degrees(sw["transmission_angle"][ok])
    print(f"Transmission angle : min {mu.min():.2f}°, max {mu.max():.2f}°")
    w4 = np.abs(sw["omega4"][ok])
    a4 = np.abs(sw["alpha4"][ok])
    print(f"Max |ω4|           : {w4.max():.4f} rad/s")
    print(f"Max |α4|           : {a4.max():.4f} rad/s²")

    if args.csv:
        cols = ["theta2", "theta3", "theta4", "omega3", "omega4",
                "alpha3", "alpha4", "transmission_angle"]
        with open(args.csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow([f"{c}_deg" if c.startswith("theta") or c == "transmission_angle"
                        else c for c in cols])
            for i in range(len(sw["theta2"])):
                row = []
                for c in cols:
                    v = sw[c][i]
                    if c.startswith("theta") or c == "transmission_angle":
                        v = math.degrees(v)
                    row.append(f"{v:.6f}")
                w.writerow(row)
        print(f"Wrote {len(sw['theta2'])} rows to {args.csv}")

    if args.plot:
        from .plotting import plot_sweep
        fig = plot_sweep(fb, omega2=omega2, branch=args.branch, n=args.steps)
        fig.savefig(args.plot, dpi=150)
        print(f"Saved plot to {args.plot}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="linkagekit",
                                description="Kinematic analysis of planar four-bar linkages.")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(dest="command", required=True)
    a = sub.add_parser("analyze", help="analyse a four-bar linkage over one crank turn")
    a.add_argument("--a", type=float, required=True, help="crank length")
    a.add_argument("--b", type=float, required=True, help="coupler length")
    a.add_argument("--c", type=float, required=True, help="rocker length")
    a.add_argument("--d", type=float, required=True, help="ground link length")
    a.add_argument("--ground-angle", type=float, default=0.0, help="ground link angle [deg]")
    a.add_argument("--rpm", type=float, default=60.0, help="crank speed [rpm] (default 60)")
    a.add_argument("--branch", choices=["open", "crossed"], default="open")
    a.add_argument("--steps", type=int, default=361, help="number of crank positions")
    a.add_argument("--csv", help="write the full sweep to this CSV file")
    a.add_argument("--plot", help="save kinematic plots to this image file (needs matplotlib)")
    a.set_defaults(func=analyze)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
