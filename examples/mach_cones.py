#!/usr/bin/env python3
"""
Mach Cone Visualization
========================
Shows how Mach cones change with speed.

Run: python examples/mach_cones.py
"""

import sys
import os
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.shock import normal_shock
from src.plot import plot_mach_cones, plot_normal_shock_sweep


def main():
    print("🔺 MACH CONE VISUALIZATION")
    print("=" * 50)
    print("""
  When you go faster than sound, pressure waves
  can't spread out spherically — they pile up into a CONE.

  The Mach angle μ (mu) tells you how narrow the cone is:
    sin(μ) = 1 / Mach
    μ = arcsin(1 / Mach)

  Faster = Narrower cone!
""")

    # Show Mach cones at different speeds
    mach_numbers = [5, 8, 10, 15, 20, 25]
    print("  Mach  |  Mach Angle  |  Cone Half-Angle")
    print("  ------|--------------|------------------")
    for M in mach_numbers:
        mu = __import__('math').degrees(__import__('math').asin(1.0 / M))
        print(f"  {M:5.1f}  |  {mu:10.1f}°   |  {mu:10.1f}°")

    print("\n  📈 Generating Mach cone visualization...")
    plot_mach_cones(tuple(mach_numbers), show=True)

    # Also show normal shock properties for context
    print("\n" + "=" * 50)
    print("📊 NORMAL SHOCK PROPERTIES AT THESE MACH NUMBERS")
    print("=" * 50)
    print("  (What happens at the TIP of the cone — stagnation point)")
    print()
    print(f"  {'Mach':>5}  {'M_after':>7}  {'p₂/p₁':>7}  {'ρ₂/ρ₁':>7}  {'T₂/T₁':>7}  {'p₀₂/p₀₁':>9}")
    print(f"  {'-'*5}  {'-'*7}  {'-'*7}  {'-'*7}  {'-'*7}  {'-'*9}")

    for M in mach_numbers:
        ns = normal_shock(M)
        print(f"  {M:5.1f}  {ns['mach_after']:7.3f}  {ns['pressure_ratio']:7.1f}  "
              f"{ns['density_ratio']:7.2f}  {ns['temperature_ratio']:7.1f}  "
              f"{ns['stagnation_pressure_ratio']:9.5f}")

    print("\n  📈 Generating normal shock sweep plot...")
    plot_normal_shock_sweep(show=True)

    print("\n✅ Done!")
    print("""
  INSIGHTS:
  ────────
  • At Mach 5: Cone is ~11.5° wide — still quite broad
  • At Mach 25: Cone is only ~2.3° wide — needle-thin!
  • The cone is the boundary reached by a pressure disturbance;
    flow outside it has not yet received that disturbance
  • This is why hypersonic vehicles have sharp noses:
    to keep the shock close and reduce drag
""")


if __name__ == "__main__":
    main()
