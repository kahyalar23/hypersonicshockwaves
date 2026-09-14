"""
Interactive Demo — ELI5 Shock Wave Explorer
============================================
Run with: python -m src.demo

A menu-driven interactive tool for exploring shock waves.
No coding required — just pick a number!
"""

import sys
import os

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.shock import (
    normal_shock_pretty, oblique_shock_pretty, expansion_fan_pretty,
    bow_shock, compare_all_pretty
)
from src.plot import (
    plot_normal_shock_sweep, plot_theta_beta_mach, plot_mach_cones,
    plot_stagnation_heating, plot_oblique_heatmap, plot_shock_comparison,
    plot_artemis_profile, generate_all_plots
)


def clear_screen():
    """Clear terminal screen."""
    os.system('cls' if os.name == 'nt' else 'clear')


def print_header(title: str):
    """Print a nice header."""
    width = 60
    print("\n" + "=" * width)
    print(f"  {title}")
    print("=" * width)


def print_menu():
    """Display the main menu."""
    print_header("HYPERSONIC SHOCK WAVE EXPLORER")
    print("""
  1. Normal Shock Calculator        (head-on collision)
  2. Oblique Shock Calculator       (angled slice)
  3. Expansion Fan Calculator       (air spreading out)
  4. Bow Shock Visualizer           (capsule shield)
  5. Compare All Shock Types        (side-by-side)
  6. Artemis Re-entry Demo          (NASA real mission!)
  7. Mach Cone Visualizer           (see the cones!)
  8. Stagnation Heating Chart       (how hot does it get?)
  9. θ-β-M Diagram                  (classic chart)
  10. Oblique Shock Heatmap         (pressure map)
  11. Generate ALL Plots            (save to assets/)
  12. Exit

  [TIP] Start with option 1 or 6!
""")


def get_float(prompt: str, default: float = None, min_val: float = None) -> float:
    """Get a float from user with validation."""
    while True:
        try:
            if default is not None:
                user_input = input(f"{prompt} [{default}]: ").strip()
                if not user_input:
                    return default
            else:
                user_input = input(f"{prompt}: ").strip()

            value = float(user_input)
            if min_val is not None and value < min_val:
                print(f"  [ERR] Must be >= {min_val}")
                continue
            return value
        except ValueError:
            print("  [ERR] Please enter a valid number")


def get_int(prompt: str, default: int = None, min_val: int = None, max_val: int = None) -> int:
    """Get an integer from user with validation."""
    while True:
        try:
            if default is not None:
                user_input = input(f"{prompt} [{default}]: ").strip()
                if not user_input:
                    return default
            else:
                user_input = input(f"{prompt}: ").strip()

            value = int(user_input)
            if min_val is not None and value < min_val:
                print(f"  [ERR] Must be >= {min_val}")
                continue
            if max_val is not None and value > max_val:
                print(f"  [ERR] Must be <= {max_val}")
                continue
            return value
        except ValueError:
            print("  [ERR] Please enter a valid integer")


def option_normal_shock():
    """Option 1: Normal shock calculator."""
    print_header("1. NORMAL SHOCK — HEAD-ON COLLISION")
    print("""
  Imagine running into a wall of compressed air.
  The air can't get out of the way — it piles up!

  Used for: Stagnation point (nose tip), blunt bodies
""")
    mach = get_float("Enter Mach number", default=7.6, min_val=1.01)
    gamma = get_float("Gamma (air stiffness)", default=1.4, min_val=1.0)

    print("\n" + normal_shock_pretty(mach, gamma))

    # Offer to plot
    if input("\n[PLOT] Show sweep plot (Mach 1.2-25)? [y/N]: ").lower() == 'y':
        plot_normal_shock_sweep(show=True)
        print("  [OK] Plot displayed")


def option_oblique_shock():
    """Option 2: Oblique shock calculator."""
    print_header("2. OBLIQUE SHOCK — ANGLED SLICE")
    print("""
  Air flows over a wedge/ramp at an angle.
  Like a knife slicing through butter — weaker than head-on!

  Used for: Wing leading edges, inlet ramps, cones
""")
    mach = get_float("Enter Mach number", default=10.0, min_val=1.01)

    print("\n  Angle type:")
    print("    1. Deflection angle (θ) — wedge half-angle")
    print("    2. Shock angle (β) — wave angle from flow")
    choice = get_int("Choose", default=1, min_val=1, max_val=2)

    angle = get_float("Enter angle (degrees)", default=20.0, min_val=0.1)
    angle_type = "deflection" if choice == 1 else "shock"

    weak = True
    if angle_type == "deflection":
        weak_input = input("Weak shock solution? [Y/n]: ").lower()
        weak = weak_input != 'n'

    gamma = get_float("Gamma", default=1.4, min_val=1.0)

    try:
        print("\n" + oblique_shock_pretty(mach, angle, angle_type, weak, gamma))
    except ValueError as e:
        print(f"\n  [ERR] {e}")
        print("  [TIP] Try a smaller angle or higher Mach number")

    # Offer to plot
    if input("\n[PLOT] Show θ-β-M diagram? [y/N]: ").lower() == 'y':
        plot_theta_beta_mach(show=True)
        print("  [OK] Plot displayed")


def option_expansion_fan():
    """Option 3: Expansion fan calculator."""
    print_header("3. EXPANSION FAN — AIR SPREADING OUT")
    print("""
  Air flows around a CORNER that turns AWAY.
  The air expands, speeds up, and cools down!
  (Opposite of a shock — no entropy rise, reversible)

  Used for: Nozzle expansion, shoulder of a body, convex corners
""")
    mach = get_float("Enter Mach number", default=5.0, min_val=1.0)
    turn = get_float("Turn angle (degrees)", default=10.0, min_val=0.1)
    gamma = get_float("Gamma", default=1.4, min_val=1.0)

    print("\n" + expansion_fan_pretty(mach, turn, gamma))


def option_bow_shock():
    """Option 4: Bow shock visualizer."""
    print_header("4. BOW SHOCK — CURVED SHIELD")
    print("""
  A detached curved shock wraps around a blunt nose.
  Like a protective bubble of compressed air!

  Used for: Capsules (Apollo, Orion), blunt nose cones
  The standoff distance creates an 'air cushion' that
  keeps the hottest gas away from the vehicle surface.
""")
    mach = get_float("Enter Mach number", default=7.6, min_val=2.0)
    radius = get_float("Nose radius (meters)", default=6.0, min_val=0.01)

    print("\n  Body type:")
    print("    1. Sphere (default)")
    print("    2. Cylinder")
    body_choice = get_int("Choose", default=1, min_val=1, max_val=2)
    body_type = "sphere" if body_choice == 1 else "cylinder"

    result = bow_shock(mach, radius, body_type=body_type)
    print("\n" + result.pretty())

    # Always offer to plot
    if input("\n[PLOT] Show bow shock shape plot? [Y/n]: ").lower() != 'n':
        result.plot(show=True)
        print("  [OK] Plot displayed")


def option_compare_all():
    """Option 5: Compare all shock types."""
    print_header("5. COMPARE ALL SHOCK TYPES")
    print("""
  See all 4 shock types at the SAME Mach number.
  Great for understanding the differences!
""")
    mach = get_float("Enter Mach number", default=10.0, min_val=1.5)
    deflection = get_float("Oblique deflection angle", default=15.0, min_val=0.1)
    turn = get_float("Expansion turn angle", default=10.0, min_val=0.1)
    radius = get_float("Bow shock nose radius (m)", default=1.0, min_val=0.01)

    print("\n" + compare_all_pretty(mach, deflection, turn, radius))

    if input("\n[PLOT] Show visual comparison plot? [Y/n]: ").lower() != 'n':
        plot_shock_comparison(mach, deflection, turn, radius, show=True)
        print("  [OK] Plot displayed")


def option_artemis():
    """Option 6: Artemis re-entry demo."""
    print_header("6. ARTEMIS RE-ENTRY — NASA'S ORION MISSION")
    print("""
  NASA's Orion capsule returns from the Moon at Mach ~32!
  Let's trace the shock waves along its actual trajectory.
""")
    print("\n  Generating Artemis re-entry profile...")
    plot_artemis_profile(show=True)
    print("  [OK] Profile displayed")

    print("\n  Key moments:")
    print("    * Entry Interface:     Mach 32 @ 122 km")
    print("    * Peak Heating:        Mach 10 @ 58 km  (900 W/cm^2)")
    print("    * Peak Dynamic Press:  Mach 7.6 @ 52 km")
    print("    * Subsonic:            Mach 0.8 @ 15 km")
    print("    * Parachute Deploy:    Mach 0.3 @ 8 km")

    # Show bow shocks at key points
    if input("\n[PLOT] Show bow shocks at key points? [Y/n]: ").lower() != 'n':
        for M, name in [(32, "Entry"), (10, "Peak Heat"), (7.6, "Peak Q")]:
            print(f"\n  Generating bow shock at {name} (Mach {M})...")
            bs = bow_shock(M, nose_radius_meters=6.0)
            bs.plot(show=True)


def option_mach_cones():
    """Option 7: Mach cone visualizer."""
    print_header("7. MACH CONES — THE SOUND BARRIER")
    print("""
  At supersonic speeds, pressure waves pile up into a CONE.
  The faster you go, the narrower the cone!

  Formula: sin(μ) = 1/M  where μ = Mach angle
""")
    print("\n  Generating Mach cones at Mach 5, 10, 15, 20...")
    plot_mach_cones(show=True)
    print("  [OK] Plot displayed")


def option_stagnation_heating():
    """Option 8: Stagnation heating chart."""
    print_header("8. STAGNATION HEATING — HOW HOT?")
    print("""
  The temperature at the stagnation point (where flow stops).
  This determines what materials survive!
""")
    T_inf = get_float("Freestream temperature (K)", default=220.0, min_val=1.0)
    M_max = get_float("Max Mach to plot", default=30.0, min_val=5.0)

    plot_stagnation_heating(M_range=(5, M_max), T_inf=T_inf, show=True)
    print("  [OK] Plot displayed")


def option_theta_beta_mach():
    """Option 9: θ-β-M diagram."""
    print_header("9. θ-β-M DIAGRAM — THE CLASSIC CHART")
    print("""
  The fundamental chart for oblique shocks.
  For each Mach number, there's a curve of possible
  (shock angle β, deflection angle θ) pairs.
""")
    plot_theta_beta_mach(show=True)
    print("  [OK] Plot displayed")


def option_oblique_heatmap():
    """Option 10: Oblique shock heatmap."""
    print_header("10. OBLIQUE SHOCK HEATMAP")
    print("""
  Pressure ratio p₂/p₁ across all Mach numbers and angles.
  Red = high pressure (strong shock), Blue = low pressure.
  White region = detached shock (no solution).
""")
    plot_oblique_heatmap(show=True)
    print("  [OK] Plot displayed")


def option_generate_all():
    """Option 11: Generate all plots."""
    print_header("11. GENERATE ALL PLOTS")
    print("""
  This will create all standard plots and save them
  to the 'assets/' folder. Great for reports!
""")
    confirm = input("  This may take 30-60 seconds. Continue? [y/N]: ").lower()
    if confirm == 'y':
        generate_all_plots()
    else:
        print("  Cancelled.")


def main():
    """Main interactive loop."""
    while True:
        clear_screen()
        print_menu()

        try:
            choice = input("Pick a number (1-12): ").strip()

            if choice == "1":
                option_normal_shock()
            elif choice == "2":
                option_oblique_shock()
            elif choice == "3":
                option_expansion_fan()
            elif choice == "4":
                option_bow_shock()
            elif choice == "5":
                option_compare_all()
            elif choice == "6":
                option_artemis()
            elif choice == "7":
                option_mach_cones()
            elif choice == "8":
                option_stagnation_heating()
            elif choice == "9":
                option_theta_beta_mach()
            elif choice == "10":
                option_oblique_heatmap()
            elif choice == "11":
                option_generate_all()
            elif choice == "12":
                print("\nThanks for exploring hypersonics. Fly safe!\n")
                break
            else:
                print("  [ERR] Invalid choice. Please enter 1-12.")

        except KeyboardInterrupt:
            print("\n\nInterrupted. Goodbye!\n")
            break
        except Exception as e:
            print(f"\n  [ERR] Error: {e}")

        if choice != "12":
            input("\n  Press Enter to continue...")


if __name__ == "__main__":
    main()
