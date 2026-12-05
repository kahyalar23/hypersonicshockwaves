"""
Visualization Helpers — Simple Plotting Functions
==================================================
Easy-to-use plotting for shock waves.
All functions return the figure and optionally save/show.
"""

import math
import numpy as np
import matplotlib.pyplot as plt
from typing import Optional

from .shock import (
    normal_shock, oblique_shock, expansion_fan, bow_shock,
    BowShockResult, GAMMA
)


# ============================================================================
# STYLE SETTINGS
# ============================================================================
plt.rcParams.update({
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "font.size": 11,
    "figure.figsize": (10, 6),
})


# ============================================================================
# 1. Normal Shock Properties vs Mach
# ============================================================================
def plot_normal_shock_sweep(mach_range: tuple = (1.2, 25),
                             gamma: float = GAMMA,
                             save_path: Optional[str] = None,
                             show: bool = False) -> plt.Figure:
    """Plot how normal shock properties change with Mach number."""
    M_arr = np.linspace(mach_range[0], mach_range[1], 400)
    p_r, rho_r, T_r, p0_r = [], [], [], []

    for M in M_arr:
        ns = normal_shock(M, gamma)
        p_r.append(ns["pressure_ratio"])
        rho_r.append(ns["density_ratio"])
        T_r.append(ns["temperature_ratio"])
        p0_r.append(ns["stagnation_pressure_ratio"])

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), tight_layout=True)
    fig.suptitle(f"Normal Shock Properties (γ = {gamma})", fontsize=14, fontweight="bold")

    plots = [
        (axes[0, 0], M_arr, p_r, "Pressure Ratio p₂/p₁", "#e05c5c"),
        (axes[0, 1], M_arr, rho_r, "Density Ratio ρ₂/ρ₁", "#5c8be0"),
        (axes[1, 0], M_arr, T_r, "Temperature Ratio T₂/T₁", "#e09c5c"),
        (axes[1, 1], M_arr, p0_r, "Stagnation Pressure Recovery p₀₂/p₀₁", "#5cb85c"),
    ]

    for ax, x, y, title, color in plots:
        ax.plot(x, y, color=color, lw=2)
        ax.axvspan(5, mach_range[1], alpha=0.08, color="red", label="Hypersonic (M≥5)")
        ax.set_xlabel("Mach Number M₁")
        ax.set_ylabel(title.split()[-1])
        ax.set_title(title)
        ax.legend(fontsize=9)

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=150)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# ============================================================================
# 2. θ-β-M Diagram (Classic Oblique Shock Chart)
# ============================================================================
def plot_theta_beta_mach(mach_numbers: tuple = (2, 3, 5, 8, 10, 15, 20),
                          gamma: float = GAMMA,
                          save_path: Optional[str] = None,
                          show: bool = False) -> plt.Figure:
    """Classic θ–β–M diagram for oblique shocks."""
    fig, ax = plt.subplots(figsize=(10, 7), tight_layout=True)
    ax.set_title("θ–β–M Diagram: Oblique Shock Waves", fontsize=14, fontweight="bold")
    ax.set_xlabel("Shock Wave Angle β (degrees)")
    ax.set_ylabel("Flow Deflection Angle θ (degrees)")

    colors = plt.cm.viridis(np.linspace(0.15, 0.9, len(mach_numbers)))

    for M, col in zip(mach_numbers, colors):
        mu = math.degrees(math.asin(1.0 / M))
        betas = np.linspace(mu + 0.1, 89.9, 800)
        thetas = []

        for b in betas:
            b_rad = math.radians(b)
            num = 2.0 * (1.0 / math.tan(b_rad)) * (M**2 * math.sin(b_rad)**2 - 1.0)
            den = M**2 * (gamma + math.cos(2.0 * b_rad)) + 2.0
            thetas.append(math.degrees(math.atan(num / den)))

        ax.plot(betas, thetas, color=col, lw=1.8, label=f"M = {M}")
        # Mark max deflection
        idx_max = int(np.argmax(thetas))
        ax.plot(betas[idx_max], thetas[idx_max], "o", color=col, ms=5)

    ax.axvline(90, color="k", lw=0.8, ls="--", alpha=0.4)
    ax.legend(title="Free-stream Mach", loc="upper right", fontsize=9)
    ax.set_xlim(0, 90)
    ax.set_ylim(0, None)

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=150)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# ============================================================================
# 3. Bow Shock Shape Visualization
# ============================================================================
def plot_bow_shock_shape(result: BowShockResult,
                          save_path: Optional[str] = None,
                          show: bool = False) -> plt.Figure:
    """Plot the bow shock wrapped around a blunt body."""
    M = result.mach
    R = result.nose_radius
    delta = result.standoff_distance
    Rc = result.shock_curvature_radius

    # Billig (1967) shock shape: hyperbola asymptotic to the free-stream Mach angle mu
    mu = math.asin(1.0 / M)
    y_max = 3.0 * R
    y = np.linspace(0, y_max, 300)
    # x measured from the body vertex, positive downstream (body extends to +x);
    # the shock starts delta upstream of the nose and bends back around the body
    x_shock = -delta + Rc / math.tan(mu) ** 2 * (np.sqrt(1.0 + (y * math.tan(mu) / Rc) ** 2) - 1.0)

    # Body shape (sphere nose)
    theta = np.linspace(-math.pi / 2, math.pi / 2, 200)
    x_body = -R * np.cos(theta) + R
    y_body = R * np.sin(theta)
    mask = x_body >= 0
    x_body, y_body = x_body[mask], y_body[mask]

    fig, ax = plt.subplots(figsize=(10, 7), tight_layout=True)
    ax.set_title(
        f"Bow Shock — M∞ = {M},  δ/R = {result.standoff_ratio:.4f}",
        fontsize=13, fontweight="bold"
    )

    # Shock (top + bottom)
    ax.plot(x_shock, y, "r-", lw=2.5, label="Bow shock")
    ax.plot(x_shock, -y, "r-", lw=2.5)

    # Body
    ax.fill_betweenx(y_body, x_body, x_body.max() + R,
                     alpha=0.3, color="steelblue", label="Vehicle")
    ax.fill_betweenx(-y_body, x_body, x_body.max() + R,
                     alpha=0.3, color="steelblue")
    ax.plot(x_body, y_body, "b-", lw=2)
    ax.plot(x_body, -y_body, "b-", lw=2)

    # Free-stream arrows
    x_arr = np.full(5, x_shock.min() - R)
    y_arr = np.linspace(-3 * R, 3 * R, 5)
    for xi, yi in zip(x_arr, y_arr):
        ax.annotate("", xy=(xi + 0.6 * R, yi), xytext=(xi, yi),
                    arrowprops=dict(arrowstyle="->", color="gray", lw=1.2))

    ax.text(x_arr[2] + 0.3 * R, y_arr[-1] + 0.2 * R,
            f"M∞ = {M}", color="gray", fontsize=10)

    # Stagnation point marker
    ax.plot([0], [0], "ro", ms=8, label="Stagnation point")

    ax.set_xlabel("x [m] (axial distance from the nose)")
    ax.set_ylabel("y [m] (radial distance)")
    ax.set_aspect("equal")
    ax.legend(loc="upper right")

    # Info box
    info = (
        f"Standoff δ = {delta:.3f} m\n"
        f"Shock Rc   = {Rc:.3f} m\n"
        f"T₂/T₁      = {result.normal_shock['temperature_ratio']:.1f}\n"
        f"p₂/p₁      = {result.normal_shock['pressure_ratio']:.1f}"
    )
    ax.text(0.02, 0.97, info, transform=ax.transAxes, fontsize=9, va="top",
            bbox=dict(boxstyle="round,pad=0.4", fc="lightyellow", alpha=0.9))

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=150)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# ============================================================================
# 4. Mach Cone Visualization
# ============================================================================
def plot_mach_cones(mach_numbers: tuple = (5, 10, 15, 20),
                     save_path: Optional[str] = None,
                     show: bool = False) -> plt.Figure:
    """Show Mach cones at different hypersonic speeds."""
    if not mach_numbers or any(M <= 1 for M in mach_numbers):
        raise ValueError("All Mach numbers must be greater than 1")

    fig, axes = plt.subplots(1, len(mach_numbers), figsize=(14, 4), tight_layout=True)
    axes = np.atleast_1d(axes)
    fig.suptitle("Mach Cones at Hypersonic Speeds", fontsize=13, fontweight="bold")

    L = 5.0  # Body length (arbitrary units)
    colors = plt.cm.plasma(np.linspace(0.2, 0.85, len(mach_numbers)))

    for ax, M, col in zip(axes, mach_numbers, colors):
        mu = math.degrees(math.asin(1.0 / M))

        x = np.array([0, L])
        y_top = np.tan(math.radians(mu)) * x
        y_bot = -y_top

        ax.fill_between(x, y_bot, y_top, alpha=0.25, color=col)
        ax.plot(x, y_top, color=col, lw=2)
        ax.plot(x, y_bot, color=col, lw=2)
        ax.plot([0], [0], "ko", ms=6)

        # Free-stream arrow
        ax.annotate("", xy=(0, 0), xytext=(-1.5, 0),
                    arrowprops=dict(arrowstyle="->", color="gray", lw=1.5))

        ax.set_title(f"M = {M}\nMach angle μ = {mu:.1f}°", fontsize=10)
        ax.set_xlim(-1.8, L + 0.5)
        ax.set_ylim(-2, 2)
        ax.set_aspect("equal")
        ax.axis("off")

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=150)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# ============================================================================
# 5. Stagnation Heating vs Mach
# ============================================================================
def plot_stagnation_heating(M_range: tuple = (5, 30),
                             T_inf: float = 220.0,
                             save_path: Optional[str] = None,
                             show: bool = False) -> plt.Figure:
    """Adiabatic wall temperature vs Mach (simplified)."""
    gamma = GAMMA
    r = 0.845  # Turbulent recovery factor

    M_arr = np.linspace(M_range[0], M_range[1], 300)
    T_stag = T_inf * (1.0 + (gamma - 1) / 2.0 * M_arr**2)
    T_aw = T_inf * (1.0 + r * (gamma - 1) / 2.0 * M_arr**2)

    fig, ax = plt.subplots(figsize=(10, 5), tight_layout=True)
    ax.plot(M_arr, T_stag, "r-", lw=2, label="Stagnation temperature T₀")
    ax.plot(M_arr, T_aw, "b--", lw=2, label="Adiabatic wall temp T_aw")

    # Material melting points
    ax.axhline(1811, color="orange", ls=":", lw=1.5, label="Steel melts ~1811 K")
    ax.axhline(3695, color="purple", ls=":", lw=1.5, label="Tungsten melts ~3695 K")
    ax.axhline(3000, color="green", ls=":", lw=1.5, label="Carbon sublimates ~3000 K")

    ax.axvspan(5, M_range[1], alpha=0.06, color="red", label="Hypersonic regime")

    # Artemis marker
    M_art = 7.6
    T_art = T_inf * (1.0 + (gamma - 1) / 2.0 * M_art**2)
    ax.annotate(f"Artemis M≈{M_art}\nT₀≈{T_art:.0f} K",
                xy=(M_art, T_art), xytext=(M_art + 2, T_art + 500),
                arrowprops=dict(arrowstyle="->", color="black"), fontsize=9)

    ax.set_xlabel("Mach Number")
    ax.set_ylabel("Temperature (K)")
    ax.set_title(f"Stagnation & Wall Temperatures (T∞ = {T_inf} K)", fontweight="bold")
    ax.legend(fontsize=9)

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=150)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# ============================================================================
# 6. Oblique Shock Pressure Heatmap
# ============================================================================
def plot_oblique_heatmap(M_range: tuple = (5, 25),
                          theta_range: tuple = (5, 45),
                          gamma: float = GAMMA,
                          save_path: Optional[str] = None,
                          show: bool = False) -> plt.Figure:
    """Heatmap of pressure ratio over (Mach, deflection angle) space."""
    M_arr = np.linspace(M_range[0], M_range[1], 80)
    theta_arr = np.linspace(theta_range[0], theta_range[1], 80)
    Z = np.full((len(theta_arr), len(M_arr)), np.nan)

    for j, M in enumerate(M_arr):
        for i, th in enumerate(theta_arr):
            try:
                os_ = oblique_shock(M, th, "deflection", gamma=gamma)
                Z[i, j] = os_["pressure_ratio"]
            except ValueError:
                Z[i, j] = np.nan  # Detached shock

    fig, ax = plt.subplots(figsize=(10, 6), tight_layout=True)
    pcm = ax.pcolormesh(M_arr, theta_arr, Z, cmap="hot_r", shading="auto")
    fig.colorbar(pcm, ax=ax, label="Pressure Ratio p₂/p₁")
    ax.contour(M_arr, theta_arr, Z, levels=10, colors="white", linewidths=0.5, alpha=0.5)
    ax.set_xlabel("Free-stream Mach Number M₁")
    ax.set_ylabel("Deflection Angle θ (degrees)")
    ax.set_title("Oblique Shock Pressure Ratio p₂/p₁ (γ = 1.4)", fontweight="bold")

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=150)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# ============================================================================
# 7. Shock Comparison Side-by-Side
# ============================================================================
def plot_shock_comparison(mach: float = 10,
                           deflection: float = 15,
                           turn: float = 10,
                           nose_radius: float = 1.0,
                           save_path: Optional[str] = None,
                           show: bool = False) -> plt.Figure:
    """Visual comparison of all 4 shock types at same Mach."""
    from .shock import compare_all

    results = compare_all(mach, deflection, turn, nose_radius)

    fig, axes = plt.subplots(2, 2, figsize=(12, 10), tight_layout=True)
    fig.suptitle(f"Shock Wave Comparison at Mach {mach}", fontsize=14, fontweight="bold")

    # ---- Normal Shock ----
    ax = axes[0, 0]
    ax.set_title("1. Normal Shock (Head-on)")
    ax.text(0.5, 0.7, f"M₁ = {mach}\nM₂ = {results['normal']['mach_after']:.2f}\n"
           f"p₂/p₁ = {results['normal']['pressure_ratio']:.1f}\n"
           f"T₂/T₁ = {results['normal']['temperature_ratio']:.1f}",
           ha="center", va="center", transform=ax.transAxes, fontsize=12,
           bbox=dict(boxstyle="round,pad=0.5", fc="lightcoral", alpha=0.8))
    ax.text(0.5, 0.2, "Air hits a wall\nhead-on\nStrongest heating",
           ha="center", va="center", transform=ax.transAxes, fontsize=10, color="darkred")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    # ---- Oblique Shock ----
    ax = axes[0, 1]
    ax.set_title(f"2. Oblique Shock (θ = {deflection}°)")
    o = results["oblique"]
    ax.text(0.5, 0.7, f"M₁ = {mach}\nβ = {o['shock_angle_deg']:.1f}°\n"
           f"M₂ = {o['mach_after']:.2f}\n"
           f"p₂/p₁ = {o['pressure_ratio']:.1f}",
           ha="center", va="center", transform=ax.transAxes, fontsize=12,
           bbox=dict(boxstyle="round,pad=0.5", fc="lightblue", alpha=0.8))
    ax.text(0.5, 0.2, "Air turns at\nan angle\nWeaker than normal",
           ha="center", va="center", transform=ax.transAxes, fontsize=10, color="darkblue")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    # ---- Expansion Fan ----
    ax = axes[1, 0]
    ax.set_title(f"3. Expansion Fan (Δθ = {turn}°)")
    e = results["expansion"]
    ax.text(0.5, 0.7, f"M₁ = {mach}\nM₂ = {e['mach_after']:.2f}\n"
           f"p₂/p₁ = {e['pressure_ratio']:.2f} ↓\n"
           f"T₂/T₁ = {e['temperature_ratio']:.2f} ↓",
           ha="center", va="center", transform=ax.transAxes, fontsize=12,
           bbox=dict(boxstyle="round,pad=0.5", fc="lightgreen", alpha=0.8))
    ax.text(0.5, 0.2, "Air spreads\naround a corner\nSpeeds up, cools down",
           ha="center", va="center", transform=ax.transAxes, fontsize=10, color="darkgreen")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    # ---- Bow Shock ----
    ax = axes[1, 1]
    ax.set_title(f"4. Bow Shock (R = {nose_radius}m)")
    b = results["bow"]
    ax.text(0.5, 0.7, f"M∞ = {mach}\nδ/R = {b['standoff_ratio_delta_over_R']:.3f}\n"
           f"T₂/T₁ = {b['post_shock_temp_ratio']:.1f}\n"
           f"p₀₂/p₀₁ = {b['total_pressure_recovery_p02_over_p01']:.4f}",
           ha="center", va="center", transform=ax.transAxes, fontsize=12,
           bbox=dict(boxstyle="round,pad=0.5", fc="gold", alpha=0.8))
    ax.text(0.5, 0.2, "Curved shock\nstands before body\nReduces local heating",
           ha="center", va="center", transform=ax.transAxes, fontsize=10, color="darkgoldenrod")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=150)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# ============================================================================
# 8. Artemis Re-entry Profile
# ============================================================================
def plot_artemis_profile(save_path: Optional[str] = None,
                          show: bool = False) -> plt.Figure:
    """Illustrative Orion re-entry: Mach, altitude, and heating vs time."""
    # Approximate educational trajectory points, not flight-certified data.
    # (time_s, mach, altitude_km, heat_flux_W_cm2)
    trajectory = [
        (0, 32, 122, 0),           # Entry interface
        (60, 28, 95, 150),
        (120, 22, 80, 400),
        (180, 16, 70, 600),
        (240, 12, 62, 800),
        (300, 10, 58, 900),        # Peak heating ~Mach 10
        (360, 8.5, 55, 850),
        (420, 7.6, 52, 700),       # Peak dynamic pressure ~Mach 7.6
        (480, 6, 48, 500),
        (540, 4, 42, 200),
        (600, 2.5, 35, 50),
        (660, 1.2, 25, 10),
        (720, 0.8, 15, 2),         # Subsonic
        (780, 0.3, 8, 0),          # Parachute deploy
    ]

    times = [t[0] for t in trajectory]
    machs = [t[1] for t in trajectory]
    alts = [t[2] for t in trajectory]
    heats = [t[3] for t in trajectory]

    fig, axes = plt.subplots(3, 1, figsize=(10, 12), tight_layout=True)
    fig.suptitle("Orion Re-entry: Educational Profile", fontsize=14, fontweight="bold")

    # Mach vs Time
    axes[0].plot(times, machs, "r-o", lw=2, ms=4)
    axes[0].axhline(5, color="red", ls="--", alpha=0.5, label="Hypersonic boundary")
    axes[0].axhline(1, color="gray", ls="--", alpha=0.5, label="Sonic")
    axes[0].set_ylabel("Mach Number")
    axes[0].set_title("Mach Number vs Time")
    axes[0].legend(fontsize=9)

    # Altitude vs Time
    axes[1].plot(times, alts, "b-o", lw=2, ms=4)
    axes[1].set_ylabel("Altitude (km)")
    axes[1].set_title("Altitude vs Time")

    # Heat Flux vs Time
    axes[2].plot(times, heats, "orange", marker="o", lw=2, ms=4)
    axes[2].set_ylabel("Heat Flux (W/cm²)")
    axes[2].set_xlabel("Time (seconds)")
    axes[2].set_title("Stagnation Point Heat Flux")

    # Mark key events
    for ax in axes:
        ax.axvline(300, color="red", ls=":", alpha=0.7)
        ax.text(300, ax.get_ylim()[1]*0.9, "Peak Heating", fontsize=8, color="red")
        ax.axvline(420, color="blue", ls=":", alpha=0.7)
        ax.text(420, ax.get_ylim()[1]*0.9, "Peak Q", fontsize=8, color="blue")
        ax.axvline(780, color="green", ls=":", alpha=0.7)
        ax.text(780, ax.get_ylim()[1]*0.9, "Chute Deploy", fontsize=8, color="green")

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=150)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# ============================================================================
# HIGH-LEVEL: Generate all standard plots
# ============================================================================
def generate_all_plots(output_dir: str = "assets", show: bool = False):
    """Generate all standard plots and save to output_dir."""
    import os
    os.makedirs(output_dir, exist_ok=True)

    print("[PLOT] Generating all plots...")

    plot_normal_shock_sweep(save_path=f"{output_dir}/normal_shock_sweep.png")
    print("  [OK] Normal shock sweep")

    plot_theta_beta_mach(save_path=f"{output_dir}/theta_beta_mach.png")
    print("  [OK] theta-beta-M diagram")

    plot_mach_cones(save_path=f"{output_dir}/mach_cones.png")
    print("  [OK] Mach cones")

    plot_stagnation_heating(save_path=f"{output_dir}/stagnation_heating.png")
    print("  [OK] Stagnation heating")

    plot_oblique_heatmap(save_path=f"{output_dir}/oblique_heatmap.png")
    print("  [OK] Oblique shock heatmap")

    plot_shock_comparison(save_path=f"{output_dir}/shock_comparison.png")
    print("  [OK] Shock comparison")

    plot_artemis_profile(save_path=f"{output_dir}/artemis_profile.png")
    print("  [OK] Artemis profile")

    # Bow shock at key Artemis points
    for M, label in [(7.6, "M7.6_peak_Q"), (10, "M10_peak_heat"), (25, "M25_entry")]:
        bs = bow_shock(M, nose_radius_meters=6.0)
        bs.plot(save_path=f"{output_dir}/bow_shock_{label}.png", show=False)
        print(f"  [OK] Bow shock {label}")

    print(f"\n[OK] All plots saved to {output_dir}/")
