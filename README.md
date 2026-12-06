# linkagekit

[![tests](https://github.com/mmshnbm-ship-it/linkagekit/actions/workflows/tests.yml/badge.svg)](https://github.com/mmshnbm-ship-it/linkagekit/actions/workflows/tests.yml)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

**Kinematic analysis of planar four-bar linkages in Python.** It gives you position,
velocity and acceleration of every link, Grashof classification, transmission
angle, toggle positions, rocker swing and time ratio. Plots and animations are included.

The library is written for mechanical-engineering students and engineers who
want to check hand calculations from a *Machine Dynamics* or *Mechanisms* course,
or explore a design quickly, without a full multibody package.

<p align="center">
  <img src="docs/images/wiper.gif" width="420" alt="Animated windshield-wiper linkage">
</p>

## Features

- **Position analysis** in closed form (Freudenstein / Norton) for both the *open* and *crossed* branches
- **Velocity and acceleration** of the coupler and rocker for any crank speed and crank angular acceleration
- **Coupler-point** path, velocity and acceleration
- **Grashof classification**: crank-rocker, double-crank, double-rocker, rocker-crank, change-point, triple-rocker
- **Transmission angle** over the full cycle
- **Crank-rocker design helpers**: toggle positions, rocker limits, swing angle, time ratio
- **Full-cycle sweep** returned as NumPy arrays. Positions that cannot be assembled are returned as `nan` instead of crashing
- **Plots and GIF animation** through matplotlib (optional)
- **Command-line tool** with CSV export
- Tested against a textbook example and against finite-difference derivatives

## Installation

```bash
pip install linkagekit            # core (NumPy only)
pip install "linkagekit[plot]"    # with matplotlib plotting
```

From source:

```bash
git clone https://github.com/mmshnbm-ship-it/linkagekit.git
cd linkagekit
pip install -e ".[dev]"
pytest
```

## Quick start

```python
import math
from linkagekit import FourBar

# Norton, Design of Machinery, Example 4-1
fb = FourBar(a=40, b=120, c=80, d=100)   # crank, coupler, rocker, ground

s = fb.solve(math.radians(40), omega2=25.0, alpha2=0.0)
print(math.degrees(s.theta3), math.degrees(s.theta4))   # 20.298, 57.325
print(s.omega3, s.omega4, s.alpha3, s.alpha4)
print(math.degrees(s.transmission_angle))

print(fb.grashof())                       # 'crank-rocker'
lo, hi = fb.rocker_limits()
print(math.degrees(hi - lo), fb.time_ratio())
```

Sweep a full crank revolution:

```python
sweep = fb.sweep(n=361, omega2=25.0)      # dict of NumPy arrays
sweep["theta4"], sweep["omega4"], sweep["alpha4"], sweep["transmission_angle"]
```

Plot it:

```python
from linkagekit.plotting import plot_sweep, plot_linkage, animate

plot_sweep(fb, omega2=25.0).savefig("kinematics.png")
plot_linkage(fb, math.radians(40))
animate(fb).save("linkage.gif", writer="pillow")
```

## Command line

```console
$ linkagekit analyze --a 35 --b 160 --c 45 --d 165 --rpm 45 --csv sweep.csv --plot sweep.png
Four-bar linkage  a=35  b=160  c=45  d=165
Grashof class      : crank-rocker
Crank speed        : 45 rpm = 4.7124 rad/s
Rocker range       : 53.78° to 156.56°
Rocker swing angle : 102.79°
Time ratio         : 1.0281
Transmission angle : min 30.75°, max 89.92°
Max |ω4|           : 4.0241 rad/s
Max |α4|           : 32.3023 rad/s²
```

## Example: windshield wiper

[`examples/windshield_wiper.py`](examples/windshield_wiper.py) models a car wiper
drive as a crank-rocker. The motor turns the crank and the wiper pivot oscillates.
The example reports the wiping angle, the wipes per minute, the peak angular
speed and acceleration of the wiper, and the minimum transmission angle.

![Wiper kinematics](docs/images/wiper_kinematics.png)

## Conventions

| Symbol | Link | Note |
|---|---|---|
| `d` | 1, ground | from crank pivot O2 to rocker pivot O4, at angle `theta1` |
| `a` | 2, crank | input, pivoted at O2 |
| `b` | 3, coupler | joins A (crank tip) and B (rocker tip) |
| `c` | 4, rocker | output, pivoted at O4 |

All angles are in **radians**, measured counter-clockwise from the global x-axis.
The output angles θ3 and θ4 are wrapped to (−π, π]. Lengths can use any
consistent unit.

## Roadmap

Contributions are welcome! Planned:

- [ ] Slider-crank and inverted slider-crank
- [ ] Static and dynamic force analysis (joint forces, input torque)
- [ ] Three-position synthesis
- [ ] Six-bar (Watt / Stephenson) linkages
- [ ] Interactive Jupyter widget

See [CONTRIBUTING.md](CONTRIBUTING.md) to get started.

## References

- R. L. Norton, *Design of Machinery*, McGraw-Hill.
- J. J. Uicker, G. R. Pennock, J. E. Shigley, *Theory of Machines and Mechanisms*, Oxford University Press.

## License

[MIT](LICENSE) © 2026 Mahamod Al Baridi
