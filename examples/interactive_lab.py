#!/usr/bin/env python3
"""
Interactive Lab — Playground for Experimenting
===============================================
A script you can modify and re-run to explore "what if" scenarios.

Run: python examples/interactive_lab.py
Then edit this file and re-run!
"""

import sys
import os
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.shock import (
    normal_shock, oblique_shock, expansion_fan, bow_shock,
    compare_all_pretty
)
from src.plot import (
    plot_normal_shock_sweep, plot_theta_beta_mach,
    plot_mach_cones, plot_stagnation_heating,
    plot_oblique_heatmap, plot_shock_comparison,
    generate_all_plots
)


# ============================================================================
# 🎯 EDIT THESE PARAMETERS TO EXPLORE!
# ============================================================================

# Test Mach numbers to explore
TEST_MACHS = [5, 8, 10, 15, 20, 25]

# Oblique shock: wedge angle (deflection angle θ)
WEDGE_ANGLE = 15  # degrees

# Expansion fan: corner turn angle
CORNER_TURN = 10  # degrees

# Bow shock: nose radius in meters
NOSE_RADIUS = 1.0  # meters

# Vehicle types to compare
VEHICLES = [
    {"name": "Orion Capsule", "mach": 7.6, "radius": 6.0},
    {"name": "Apollo Capsule", "mach": 11, "radius": 6.5},
    {"name": "Starship (belly)", "mach": 20, "radius": 9.0},
    {"name": "Sharp Cone", "mach": 15, "radius": 0.5},
]


# ============================================================================
# 🔬 ANALYSIS FUNCTIONS (don't edit unless you want to)
# ============================================================================

def analyze_mach_sweep():
    """Analyze normal shock properties across Mach range."""
    print("=" * 60)
    print("📊 MACH SWEEP: Normal Shock Properties")
    print("=" * 60)
    print(f"  {'Mach':>5}  {'M₂':>6}  {'p₂/p₁':>7}  {'ρ₂/ρ₁':>7}  {'T₂/T₁':>7}  {'p₀₂/p₀₁':>9}")
    print(f"  {'-'*5}  {'-'*6}  {'-'*7}  {'-'*7}  {'-'*7}  {'-'*9}")

    for M in TEST_MACHS:
        ns = normal_shock(M)
        print(f"  {M:5.1f}  {ns['mach_after']:6.3f}  {ns['pressure_ratio']:7.1f}  "
              f"{ns['density_ratio']:7.2f}  {ns['temperature_ratio']:7.1f}  "
              f"{ns['stagnation_pressure_ratio']:9.5f}")

    # Plot it
    plot_normal_shock_sweep(show=True)


def analyze_oblique_shocks():
    """Analyze oblique shocks at different Mach numbers."""
    print("\n" + "=" * 60)
    print(f"🔪 OBLIQUE SHOCKS: θ = {WEDGE_ANGLE}° Wedge")
    print("=" * 60)
    print(f"  {'Mach':>5}  {'β':>6}  {'M₂':>6}  {'p₂/p₁':>7}  {'T₂/T₁':>7}  {'Weak?':>5}")
    print(f"  {'-'*5}  {'-'*6}  {'-'*6}  {'-'*7}  {'-'*7}  {'-'*5}")

    for M in TEST_MACHS:
        try:
            os_ = oblique_shock(M, WEDGE_ANGLE, "deflection")
            print(f"  {M:5.1f}  {os_['shock_angle_deg']:6.1f}  {os_['mach_after']:6.3f}  "
                  f"{os_['pressure_ratio']:7.1f}  {os_['temperature_ratio']:7.1f}  "
                  f"{'Yes':>5}")
        except ValueError as e:
            print(f"  {M:5.1f}  {'DETACHED':>6}  {'---':>6}  {'---':>7}  {'---':>7}  {'No':>5}")

    plot_theta_beta_mach(show=True)


def analyze_expansion_fans():
    """Analyze expansion fans."""
    print("\n" + "=" * 60)
    print(f"🌊 EXPANSION FANS: Δθ = {CORNER_TURN}° Turn")
    print("=" * 60)
    print(f"  {'Mach':>5}  {'M₂':>6}  {'p₂/p₁':>7}  {'T₂/T₁':>7}  {'ν₁':>6}  {'ν₂':>6}")
    print(f"  {'-'*5}  {'-'*6}  {'-'*7}  {'-'*7}  {'-'*6}  {'-'*6}")

    for M in TEST_MACHS:
        ef = expansion_fan(M, CORNER_TURN)
        print(f"  {M:5.1f}  {ef['mach_after']:6.3f}  {ef['pressure_ratio']:7.3f}  "
              f"{ef['temperature_ratio']:7.3f}  {ef['nu_before_deg']:6.1f}  {ef['nu_after_deg']:6.1f}")


def analyze_bow_shocks():
    """Analyze bow shocks for different vehicles."""
    print("\n" + "=" * 60)
    print("🛡️ BOW SHOCKS: Different Vehicles")
    print("=" * 60)
    print(f"  {'Vehicle':<18}  {'Mach':>5}  {'R(m)':>5}  {'δ/R':>6}  {'δ(m)':>6}  {'T₂/T₁':>7}")
    print(f"  {'-'*18}  {'-'*5}  {'-'*5}  {'-'*6}  {'-'*6}  {'-'*7}")

    for v in VEHICLES:
        bs = bow_shock(v["mach"], nose_radius_meters=v["radius"])
        s = bs.summary()
        print(f"  {v['name']:<18}  {v['mach']:5.1f}  {v['radius']:5.1f}  "
              f"{s['standoff_ratio_delta_over_R']:6.3f}  {s['standoff_distance_m']:6.2f}  "
              f"{s['stagnation_temp_ratio']:7.1f}")

    # Plot each
    for v in VEHICLES:
        bs = bow_shock(v["mach"], nose_radius_meters=v["radius"])
        bs.plot(show=True)


def analyze_mach_cones():
    """Show Mach cones."""
    print("\n" + "=" * 60)
    print("🔺 MACH CONES")
    print("=" * 60)
    plot_mach_cones(tuple(TEST_MACHS), show=True)


def analyze_heating():
    """Stagnation heating analysis."""
    print("\n" + "=" * 60)
    print("🔥 STAGNATION HEATING")
    print("=" * 60)
    plot_stagnation_heating(M_range=(min(TEST_MACHS), max(TEST_MACHS)), show=True)


def analyze_heatmap():
    """Oblique shock pressure heatmap."""
    print("\n" + "=" * 60)
    print("🗺️ OBLIQUE SHOCK HEATMAP")
    print("=" * 60)
    plot_oblique_heatmap(show=True)


def analyze_comparison():
    """Side-by-side comparison at a reference Mach."""
    REF_MACH = 10
    print("\n" + "=" * 60)
    print(f"🔬 COMPARISON AT MACH {REF_MACH}")
    print("=" * 60)
    print(compare_all_pretty(REF_MACH, WEDGE_ANGLE, CORNER_TURN, NOSE_RADIUS))
    plot_shock_comparison(REF_MACH, WEDGE_ANGLE, CORNER_TURN, NOSE_RADIUS, show=True)


def generate_report():
    """Generate all plots for a report."""
    print("\n" + "=" * 60)
    print("📄 GENERATING REPORT PLOTS")
    print("=" * 60)
    generate_all_plots()


# ============================================================================
# 🎮 MAIN MENU
# ============================================================================

def main():
    print("🧪 INTERACTIVE HYPERSONIC LAB")
    print("=" * 50)
    print("""
  This is your playground! Edit the parameters at the top
  of this file, then re-run to see different results.

  Current settings:
    Test Machs:     {TEST_MACHS}
    Wedge angle:    {WEDGE_ANGLE}°
    Corner turn:    {CORNER_TURN}°
    Nose radius:    {NOSE_RADIUS} m
""".format(
        TEST_MACHS=TEST_MACHS,
        WEDGE_ANGLE=WEDGE_ANGLE,
        CORNER_TURN=CORNER_TURN,
        NOSE_RADIUS=NOSE_RADIUS
    ))

    analyses = [
        ("1", "MACH SWEEP (Normal Shock)", analyze_mach_sweep),
        ("2", "OBLIQUE SHOCKS", analyze_oblique_shocks),
        ("3", "EXPANSION FANS", analyze_expansion_fans),
        ("4", "BOW SHOCKS (Vehicles)", analyze_bow_shocks),
        ("5", "MACH CONES", analyze_mach_cones),
        ("6", "STAGNATION HEATING", analyze_heating),
        ("7", "OBLIQUE HEATMAP", analyze_heatmap),
        ("8", "COMPARISON AT MACH 10", analyze_comparison),
        ("9", "GENERATE ALL REPORT PLOTS", generate_report),
        ("0", "Exit", None),
    ]

    print("  Available analyses:")
    for key, name, _ in analyses:
        print(f"    {key}. {name}")

    while True:
        choice = input("\n  Pick analysis (0-9): ").strip()

        if choice == "0":
            print("\n👋 Happy hypersonic exploring!\n")
            break

        for key, name, func in analyses:
            if choice == key and func:
                try:
                    func()
                except Exception as e:
                    print(f"  ❌ Error: {e}")
                break
        else:
            print("  ❌ Invalid choice")


if __name__ == "__main__":
    main()
