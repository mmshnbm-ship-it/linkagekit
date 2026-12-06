"""Windshield-wiper drive modelled as a crank-rocker four-bar linkage.

The wiper motor turns the crank continuously; the rocker (wiper pivot arm)
oscillates back and forth through the wiping angle.

The dimensions below are illustrative, not taken from a specific car.
Replace them with your own measurements.

Run:  python examples/windshield_wiper.py
"""

import math

from linkagekit import FourBar

# Link lengths in millimetres
CRANK = 35.0      # a: motor crank
COUPLER = 160.0   # b: connecting rod
ROCKER = 45.0     # c: wiper pivot lever
GROUND = 165.0    # d: distance between motor shaft and wiper pivot

MOTOR_RPM = 45.0  # typical "low speed" wiper motor output

wiper = FourBar(a=CRANK, b=COUPLER, c=ROCKER, d=GROUND)
omega2 = MOTOR_RPM * 2 * math.pi / 60  # rad/s

print("Grashof class :", wiper.grashof())
lo, hi = wiper.rocker_limits()
print(f"Wiper swings from {math.degrees(lo):.1f}° to {math.degrees(hi):.1f}°"
      f"  (wiping angle {math.degrees(hi - lo):.1f}°)")
print(f"Time ratio    : {wiper.time_ratio():.3f}  (1.000 = same speed both ways)")
print(f"Wipes/minute  : {2 * MOTOR_RPM:.0f}")

sweep = wiper.sweep(n=721, omega2=omega2)
print(f"Max wiper angular speed       : {abs(sweep['omega4']).max():.3f} rad/s")
print(f"Max wiper angular acceleration: {abs(sweep['alpha4']).max():.3f} rad/s²")
print(f"Minimum transmission angle    : {math.degrees(sweep['transmission_angle'].min()):.1f}°")

# Kinematics at one instant
s = wiper.solve(math.radians(60), omega2=omega2)
print(f"\nAt crank angle 60°: θ3 = {math.degrees(s.theta3):.2f}°, θ4 = {math.degrees(s.theta4):.2f}°,"
      f" ω4 = {s.omega4:.3f} rad/s, α4 = {s.alpha4:.3f} rad/s²")

try:
    from linkagekit.plotting import animate, plot_linkage, plot_sweep
except ImportError:
    print("\nInstall matplotlib for plots:  pip install 'linkagekit[plot]'")
else:
    plot_sweep(wiper, omega2=omega2).savefig("wiper_kinematics.png", dpi=150, bbox_inches="tight")
    plot_linkage(wiper, math.radians(60)).figure.savefig("wiper_linkage.png", dpi=150, bbox_inches="tight")
    animate(wiper).save("wiper.gif", writer="pillow", fps=30)
    print("\nSaved wiper_kinematics.png, wiper_linkage.png and wiper.gif")
