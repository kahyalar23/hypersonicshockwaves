#!/usr/bin/env python3
"""
Artemis Mission Re-entry Analysis
==================================
Explores an approximate, educational Orion re-entry scenario.

Run: python examples/artemis_mission.py
"""

import sys
import os
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.shock import normal_shock_pretty, bow_shock, compare_all_pretty
from src.plot import plot_artemis_profile, generate_all_plots


def main():
    print("🚀 NASA ARTEMIS I — ORION RE-ENTRY ANALYSIS")
    print("=" * 60)
    print("""
  Orion returns from lunar orbit at ~Mach 32.
  This script analyzes three illustrative trajectory points.
""")

    # ============================================================
    # THREE KEY TRAJECTORY POINTS
    # ============================================================
    points = [
        {
            "name": "ENTRY INTERFACE",
            "mach": 32,
            "altitude_km": 122,
            "description": "First contact with atmosphere",
        },
        {
            "name": "PEAK HEATING",
            "mach": 10,
            "altitude_km": 58,
            "description": "Maximum heat flux (~900 W/cm²)",
        },
        {
            "name": "PEAK DYNAMIC PRESSURE",
            "mach": 7.6,
            "altitude_km": 52,
            "description": "Maximum structural load (max Q)",
        },
    ]

    # Orion capsule nose radius
    ORION_NOSE_RADIUS = 6.0  # meters

    for pt in points:
        print(f"\n{'='*60}")
        print(f"📍 {pt['name']} — Mach {pt['mach']} @ {pt['altitude_km']} km")
        print(f"   {pt['description']}")
        print("=" * 60)

        # Normal shock at stagnation point
        print("\n" + normal_shock_pretty(pt['mach']))

        # Bow shock around the capsule
        print("\n🛡️ BOW SHOCK AROUND ORION (R = 6 m):")
        bs = bow_shock(pt['mach'], nose_radius_meters=ORION_NOSE_RADIUS)
        print(bs.pretty())

        # Show the bow shock shape
        print("   📈 Generating bow shock visualization...")
        bs.plot(show=True)

    # ============================================================
    # COMPARISON AT PEAK HEATING
    # ============================================================
    print(f"\n{'='*60}")
    print("🔬 COMPARISON AT PEAK HEATING (Mach 10)")
    print("=" * 60)
    print(compare_all_pretty(10, deflection=15, turn=10, nose_radius=6.0))

    # ============================================================
    # FULL TRAJECTORY PROFILE
    # ============================================================
    print("\n📊 GENERATING FULL RE-ENTRY PROFILE...")
    plot_artemis_profile(show=True)

    print("\n✅ Analysis complete!")
    print("""
  KEY TAKEAWAYS:
  ─────────────
  • At Mach 32: Stagnation temp > 10,000 K — pure plasma!
  • At Mach 10: the bow shock stands ~0.9 m off the 6 m-radius heat shield (Billig correlation)
  • At Mach 7.6: Peak dynamic pressure — structural design driver
  • The bow shock 'air cushion' keeps Orion's heat shield alive
  • Without it, the capsule would melt instantly
""")


if __name__ == "__main__":
    main()
