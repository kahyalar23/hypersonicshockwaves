#!/usr/bin/env python3
"""
Shock Wave Comparison — Side by Side
=====================================
Compare all 4 shock types at the same conditions.

Run: python examples/shock_comparison.py
"""

import sys
import os
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.shock import (
    normal_shock_pretty, oblique_shock_pretty,
    expansion_fan_pretty, bow_shock, compare_all_pretty
)
from src.plot import plot_shock_comparison


def main():
    print("🔬 SHOCK WAVE COMPARISON LAB")
    print("=" * 50)
    print("""
  This script shows all 4 fundamental shock/expansion
  phenomena at the SAME Mach number for easy comparison.
""")

    # Test conditions
    MACH = 10
    DEFLECTION = 15   # Oblique shock wedge angle
    TURN = 10         # Expansion fan corner angle
    NOSE_RADIUS = 1.0 # Bow shock nose radius (meters)

    print(f"  Test Conditions: Mach {MACH}")
    print(f"  Oblique deflection: {DEFLECTION}°")
    print(f"  Expansion turn: {TURN}°")
    print(f"  Bow shock radius: {NOSE_RADIUS} m")
    print()

    # ============================================================
    # 1. NORMAL SHOCK
    # ============================================================
    print("┌" + "─" * 48 + "┐")
    print("│ 1️⃣  NORMAL SHOCK — HEAD-ON COLLISION            │")
    print("└" + "─" * 48 + "┘")
    print(normal_shock_pretty(MACH))

    # ============================================================
    # 2. OBLIQUE SHOCK
    # ============================================================
    print("┌" + "─" * 48 + "┐")
    print(f"│ 2️⃣  OBLIQUE SHOCK — θ = {DEFLECTION}° WEDGE                   │")
    print("└" + "─" * 48 + "┘")
    print(oblique_shock_pretty(MACH, DEFLECTION, "deflection"))

    # ============================================================
    # 3. EXPANSION FAN
    # ============================================================
    print("┌" + "─" * 48 + "┐")
    print(f"│ 3️⃣  EXPANSION FAN — Δθ = {TURN}° CORNER                    │")
    print("└" + "─" * 48 + "┘")
    print(expansion_fan_pretty(MACH, TURN))

    # ============================================================
    # 4. BOW SHOCK
    # ============================================================
    print("┌" + "─" * 48 + "┐")
    print(f"│ 4️⃣  BOW SHOCK — R = {NOSE_RADIUS}m BLUNT NOSE                   │")
    print("└" + "─" * 48 + "┘")
    bs = bow_shock(MACH, nose_radius_meters=NOSE_RADIUS)
    print(bs.pretty())

    # ============================================================
    # SUMMARY TABLE
    # ============================================================
    print("┌" + "─" * 48 + "┐")
    print("│ 📋 SUMMARY TABLE                                │")
    print("└" + "─" * 48 + "┘")
    print(compare_all_pretty(MACH, DEFLECTION, TURN, NOSE_RADIUS))

    # ============================================================
    # VISUAL COMPARISON
    # ============================================================
    print("┌" + "─" * 48 + "┐")
    print("│ 📊 VISUAL COMPARISON                            │")
    print("└" + "─" * 48 + "┘")
    print("\n  Generating side-by-side comparison plot...")
    plot_shock_comparison(MACH, DEFLECTION, TURN, NOSE_RADIUS, show=True)

    print("\n✅ Comparison complete!")
    print("""
  KEY INSIGHTS AT MACH 10:
  ───────────────────────
  💥 Normal Shock:     Strongest heating (T ×20.4), M→0.4
  🔪 Oblique (15°):    Weaker (T ×3.2), stays supersonic (M=5.3)
  🌊 Expansion (10°):  Cools & accelerates (M→15.7, T ×0.4)
  🛡️ Bow Shock:        Curved shield, model gives δ/R=0.41

  DESIGN LESSON:
  ─────────────
  • Use OBLIQUE shocks (ramps/cones) for inlets — less loss
  • Use EXPANSION fans for nozzles — gain thrust
  • Use BOW shocks (blunt bodies) for re-entry — protection
  • Avoid NORMAL shocks unless unavoidable — maximum loss
""")


if __name__ == "__main__":
    main()
