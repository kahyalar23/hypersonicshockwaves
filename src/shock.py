"""
Shock Wave Calculations — Simple Functions
===========================================
All the math hidden behind easy-to-use functions.
No classes, no jargon — just call the function and get results.

ELI5 Version:
- normal_shock(mach)        → Air hits a wall head-on
- oblique_shock(mach, angle) → Air slices at an angle
- expansion_fan(mach, turn) → Air spreads around a corner
- bow_shock(mach, radius)   → Curved shield around a blunt nose

All functions return a dict with plain English keys.
"""

import math
from dataclasses import dataclass
import numpy as np


# ============================================================================
# CONSTANTS (with plain English names)
# ============================================================================
GAMMA = 1.4          # Air's "stiffness" (ratio of specific heats)
R_GAS = 287.0        # Gas constant for air [J/kg·K]


def _validate_gas(gamma: float) -> None:
    if not math.isfinite(gamma) or gamma <= 1.0:
        raise ValueError(f"Gamma must be greater than 1 (got {gamma})")


def _validate_mach(mach: float, minimum: float, label: str = "Mach") -> None:
    if not math.isfinite(mach) or mach <= minimum:
        raise ValueError(f"{label} must be greater than {minimum} (got {mach})")


# ============================================================================
# HELPER: Pretty printing for results
# ============================================================================
def _format_result(title: str, data: dict, extra_lines: list = None) -> str:
    """Format a result dict into a nice readable string."""
    lines = [f"[DATA] {title}", "=" * 40]
    for key, value in data.items():
        if isinstance(value, float):
            lines.append(f"  {key}: {value:.3f}")
        else:
            lines.append(f"  {key}: {value}")
    if extra_lines:
        lines.extend(extra_lines)
    return "\n".join(lines)


# ============================================================================
# 1. NORMAL SHOCK — "The Wall"
# ============================================================================
def normal_shock(mach: float, gamma: float = GAMMA) -> dict:
    """
    Normal shock: Air slams into a flat wall head-on.

    Args:
        mach: Upstream Mach number (must be > 1, e.g., 7.6 for Artemis)
        gamma: Air stiffness (default 1.4, don't change unless you know why)

    Returns:
        dict with: mach_after, pressure_ratio, density_ratio,
                   temperature_ratio, stagnation_pressure_ratio

    Example:
        >>> result = normal_shock(7.6)
        >>> print(result['temperature_ratio'])
        12.173  # Air gets about 12x hotter.
    """
    _validate_mach(mach, 1.0)
    _validate_gas(gamma)

    M = mach
    g = gamma

    # Rankine-Hugoniot relations (the physics equations)
    # Downstream Mach number
    M2 = math.sqrt(((g - 1) * M**2 + 2) / (2 * g * M**2 - (g - 1)))

    # Ratios (downstream / upstream)
    p_ratio = (2 * g * M**2 - (g - 1)) / (g + 1)           # Pressure
    rho_ratio = ((g + 1) * M**2) / ((g - 1) * M**2 + 2)    # Density
    T_ratio = p_ratio / rho_ratio                           # Temperature
    p0_ratio = (                                           # Stagnation pressure
        ((g + 1) * M**2 / ((g - 1) * M**2 + 2)) ** (g / (g - 1)) *
        ((g + 1) / (2 * g * M**2 - (g - 1))) ** (1 / (g - 1))
    )

    return {
        "mach_before": round(M, 3),
        "mach_after": round(M2, 3),
        "pressure_ratio": round(p_ratio, 3),       # p2/p1
        "density_ratio": round(rho_ratio, 3),      # ρ2/ρ1
        "temperature_ratio": round(T_ratio, 3),    # T2/T1
        "stagnation_pressure_ratio": round(p0_ratio, 6),  # p02/p01
        "gamma": g,
    }


def normal_shock_pretty(mach: float, gamma: float = GAMMA) -> str:
    """Same as normal_shock but returns a formatted string."""
    r = normal_shock(mach, gamma)
    extra = [
        "",
        "[INFO] WHAT THIS MEANS:",
        f"  * Air piles up {r['density_ratio']:.1f}x denser",
        f"  * Pressure spikes {r['pressure_ratio']:.1f}x higher",
        f"  * Temperature jumps {r['temperature_ratio']:.1f}x hotter",
        f"  * Total pressure recovery is {r['stagnation_pressure_ratio']*100:.3f}%",
        "    (a low value means a highly irreversible shock)",
    ]
    return _format_result(f"NORMAL SHOCK at Mach {mach}", r, extra)


# ============================================================================
# 2. OBLIQUE SHOCK — "The Angled Slice"
# ============================================================================
def _theta_from_beta(M: float, beta_deg: float, g: float = GAMMA) -> float:
    """Internal: deflection angle θ from shock angle β."""
    b = math.radians(beta_deg)
    num = 2.0 * (1.0 / math.tan(b)) * (M**2 * math.sin(b)**2 - 1.0)
    den = M**2 * (g + math.cos(2.0 * b)) + 2.0
    return math.degrees(math.atan(num / den))


def _beta_from_theta(M: float, theta_deg: float, g: float = GAMMA,
                      weak: bool = True) -> float:
    """Internal: shock angle β from deflection angle θ."""
    from scipy.optimize import brentq

    if not math.isfinite(theta_deg) or theta_deg <= 0:
        raise ValueError(f"Deflection angle must be positive (got {theta_deg})")

    theta = math.radians(theta_deg)
    mu = math.degrees(math.asin(1.0 / M))  # Mach angle

    def residual(beta_deg):
        return math.radians(_theta_from_beta(M, beta_deg, g)) - theta

    # Find maximum deflection angle
    betas = np.linspace(mu + 0.01, 89.99, 2000)
    thetas = [_theta_from_beta(M, b, g) for b in betas]
    idx_max = int(np.argmax(thetas))
    theta_max = thetas[idx_max]
    beta_max = betas[idx_max]

    if theta_deg >= theta_max:
        raise ValueError(
            f"Angle {theta_deg:.1f}° too steep for Mach {M:.1f} — "
            f"max is {theta_max:.1f}°. Shock detaches!"
        )

    if weak:
        beta = brentq(residual, mu + 0.01, beta_max - 0.01)
    else:
        beta = brentq(residual, beta_max + 0.01, 89.99)
    return beta


def oblique_shock(mach: float, angle: float, angle_type: str = "deflection",
                  weak: bool = True, gamma: float = GAMMA) -> dict:
    """
    Oblique shock: Air flows over a wedge/ramp at an angle.

    Args:
        mach: Upstream Mach number (> 1)
        angle: Either deflection angle (θ) OR shock angle (β) in degrees
        angle_type: "deflection" (θ, wedge angle) or "shock" (β, wave angle)
        weak: If True, pick weak shock solution (default, what usually happens)
        gamma: Air stiffness (default 1.4)

    Returns:
        dict with: shock_angle, deflection_angle, mach_after,
                   pressure_ratio, density_ratio, temperature_ratio

    Examples:
        >>> # Wedge with 20° angle at Mach 10
        >>> oblique_shock(10, 20, "deflection")
        >>> # Known shock angle of 30° at Mach 5
        >>> oblique_shock(5, 30, "shock")
    """
    _validate_mach(mach, 1.0)
    _validate_gas(gamma)
    if not math.isfinite(angle):
        raise ValueError(f"Angle must be finite (got {angle})")

    M = mach
    g = gamma

    if angle_type == "deflection":
        theta = angle
        beta = _beta_from_theta(M, theta, g, weak)
    elif angle_type == "shock":
        mach_angle = math.degrees(math.asin(1.0 / M))
        if not mach_angle < angle < 90.0:
            raise ValueError(
                f"Shock angle must be between Mach angle {mach_angle:.2f} and 90 degrees"
            )
        beta = angle
        theta = _theta_from_beta(M, beta, g)
    else:
        raise ValueError("angle_type must be 'deflection' or 'shock'")

    # Normal component of Mach number
    M1n = M * math.sin(math.radians(beta))
    ns = normal_shock(M1n, g)

    # Downstream Mach number
    M2n = math.sqrt(
        ((g - 1) * M1n**2 + 2) / (2 * g * M1n**2 - (g - 1))
    )
    M2 = M2n / math.sin(math.radians(beta - theta))

    return {
        "mach_before": round(M, 3),
        "shock_angle_deg": round(beta, 2),
        "deflection_angle_deg": round(theta, 2),
        "mach_after": round(M2, 3),
        "pressure_ratio": round(ns["pressure_ratio"], 3),
        "density_ratio": round(ns["density_ratio"], 3),
        "temperature_ratio": round(ns["temperature_ratio"], 3),
        "stagnation_pressure_ratio": round(ns["stagnation_pressure_ratio"], 6),
        "gamma": g,
        "is_weak": weak,
    }


def oblique_shock_pretty(mach: float, angle: float,
                          angle_type: str = "deflection",
                          weak: bool = True,
                          gamma: float = GAMMA) -> str:
    """Formatted string version of oblique_shock."""
    r = oblique_shock(mach, angle, angle_type, weak, gamma)
    extra = [
        "",
        "[INFO] WHAT THIS MEANS:",
        f"  * Shock wave angled at {r['shock_angle_deg']:.1f}° from flow",
        f"  * Flow turns {r['deflection_angle_deg']:.1f}°",
        f"  * Pressure jumps {r['pressure_ratio']:.1f}x",
        f"  * Temperature jumps {r['temperature_ratio']:.1f}x",
        f"  * Downstream Mach: {r['mach_after']:.2f} "
        f"({'subsonic' if r['mach_after'] < 1 else 'supersonic'})",
    ]
    title = f"OBLIQUE SHOCK: Mach {mach}, {angle_type}={angle}°"
    return _format_result(title, r, extra)


# ============================================================================
# 3. EXPANSION FAN (Prandtl-Meyer) — "Air Spreading Out"
# ============================================================================
def _nu(M: float, g: float = GAMMA) -> float:
    """Prandtl-Meyer function ν(M) in degrees."""
    if M < 1.0:
        raise ValueError(f"Mach must be ≥ 1 (got {M})")
    A = math.sqrt((g + 1) / (g - 1))
    B = math.sqrt((g - 1) / (g + 1) * (M**2 - 1))
    return math.degrees(A * math.atan(B) - math.atan(math.sqrt(M**2 - 1)))


def _mach_from_nu(nu_deg: float, g: float = GAMMA) -> float:
    """Invert Prandtl-Meyer: find M from ν."""
    from scipy.optimize import brentq
    nu_max = _nu(1e6, g)
    if nu_deg < 0 or nu_deg > nu_max:
        raise ValueError(f"ν = {nu_deg:.1f}° outside valid range [0, {nu_max:.1f}°]")
    return brentq(lambda m: _nu(m, g) - nu_deg, 1.0, 1e5)


def expansion_fan(mach: float, turn_angle: float, gamma: float = GAMMA) -> dict:
    """
    Expansion fan: Air flows around a convex corner and spreads out.

    Args:
        mach: Upstream Mach number (≥ 1)
        turn_angle: How much the wall turns away (degrees, positive)
        gamma: Air stiffness (default 1.4)

    Returns:
        dict with: mach_after, pressure_ratio, density_ratio,
                   temperature_ratio, leading_wave_angle, trailing_wave_angle

    Example:
        >>> expansion_fan(5, 10)  # Mach 5 flow turns 10°
    """
    if not math.isfinite(mach) or mach < 1.0:
        raise ValueError(f"Mach must be at least 1 (got {mach})")
    _validate_gas(gamma)
    if not math.isfinite(turn_angle) or turn_angle <= 0:
        raise ValueError("Turn angle must be positive (convex corner)")

    M1 = mach
    g = gamma
    dtheta = turn_angle

    # Prandtl-Meyer calculation
    nu1 = _nu(M1, g)
    nu2 = nu1 + dtheta
    M2 = _mach_from_nu(nu2, g)

    # Isentropic ratios (no total pressure loss!)
    T_ratio = (1 + (g-1)/2 * M1**2) / (1 + (g-1)/2 * M2**2)
    p_ratio = T_ratio ** (g / (g - 1))
    rho_ratio = T_ratio ** (1 / (g - 1))

    # Mach wave angles
    mu1 = math.degrees(math.asin(1.0 / M1))
    mu2 = math.degrees(math.asin(1.0 / M2))

    return {
        "mach_before": round(M1, 3),
        "turn_angle_deg": round(dtheta, 2),
        "mach_after": round(M2, 3),
        "pressure_ratio": round(p_ratio, 3),      # p2/p1 (< 1, pressure drops)
        "density_ratio": round(rho_ratio, 3),     # ρ2/ρ1 (< 1)
        "temperature_ratio": round(T_ratio, 3),   # T2/T1 (< 1)
        "leading_wave_angle_deg": round(mu1, 2),
        "trailing_wave_angle_deg": round(mu2, 2),
        "nu_before_deg": round(nu1, 2),
        "nu_after_deg": round(nu2, 2),
        "gamma": g,
    }


def expansion_fan_pretty(mach: float, turn_angle: float,
                          gamma: float = GAMMA) -> str:
    """Formatted string version of expansion_fan."""
    r = expansion_fan(mach, turn_angle, gamma)
    extra = [
        "",
        "[INFO] WHAT THIS MEANS:",
        f"  * Flow turns {r['turn_angle_deg']:.1f}° around corner",
        f"  * Speeds UP from Mach {r['mach_before']:.1f} -> {r['mach_after']:.1f}",
        f"  * Pressure DROPS to {r['pressure_ratio']:.2f}x original",
        f"  * Temperature DROPS to {r['temperature_ratio']:.2f}x original",
        f"  * NO total pressure loss (isentropic = reversible!)",
        f"  * Fan spreads from {r['leading_wave_angle_deg']:.1f}° "
        f"to {r['trailing_wave_angle_deg']:.1f}°",
    ]
    return _format_result(f"EXPANSION FAN: Mach {mach} turns {turn_angle}°", r, extra)


# ============================================================================
# 4. BOW SHOCK — "The Curved Shield"
# ============================================================================
def bow_shock(mach: float, nose_radius_meters: float = 1.0,
              gamma: float = GAMMA, body_type: str = "sphere") -> "BowShockResult":
    """
    Bow shock: Detached curved shock in front of a blunt body (capsule, nose cone).

    Uses Billig (1967) correlation — the standard engineering approximation.

    Args:
        mach: Free-stream Mach number (≥ 2, typically 5+ for hypersonic)
        nose_radius_meters: Nose radius of vehicle (Orion = 6m)
        gamma: Air stiffness (default 1.4)
        body_type: "sphere" or "cylinder" (affects shape constants)

    Returns:
        BowShockResult object with .plot() method and attributes:
        - standoff_distance: How far shock stands off from nose [m]
        - standoff_ratio: δ/R (dimensionless)
        - shock_curvature_radius: Radius of curvature of the shock at the stagnation line [m]
        - pitot_pressure_ratio: Stagnation pressure divided by free-stream pressure
        - normal_shock: The normal shock at the nose tip

    Example:
        >>> shield = bow_shock(7.6, nose_radius_meters=6.0)  # Orion
        >>> shield.plot()  # Shows the shock shape!
    """
    if not math.isfinite(mach) or mach < 2.0:
        raise ValueError(f"Mach must be at least 2 for bow shock (got {mach})")
    _validate_gas(gamma)
    if not math.isfinite(nose_radius_meters) or nose_radius_meters <= 0:
        raise ValueError("Nose radius must be a positive number")
    if body_type not in ("sphere", "cylinder"):
        raise ValueError("body_type must be 'sphere' or 'cylinder'")

    # Billig (1967) correlations:
    #   standoff   delta/R = A * exp(B / M^2)
    #   curvature  Rc/R    = C * exp(D / (M - 1)^E)
    constants = {
        "sphere":   {"A": 0.143, "B": 3.24, "C": 1.143, "D": 0.54, "E": 1.2},
        "cylinder": {"A": 0.386, "B": 4.67, "C": 1.386, "D": 1.8,  "E": 0.75},
    }
    c = constants[body_type]

    R = nose_radius_meters
    M = mach
    g = gamma

    standoff = R * c["A"] * math.exp(c["B"] / M**2)
    Rc = R * c["C"] * math.exp(c["D"] / (M - 1) ** c["E"])

    # Normal shock at stagnation point (where flow hits head-on)
    ns = normal_shock(M, gamma)

    # Stagnation pressure (Rayleigh Pitot formula)
    term1 = ((g + 1)**2 * M**2 / (4 * g * M**2 - 2 * (g - 1))) ** (g / (g - 1))
    term2 = (1 - g + 2 * g * M**2) / (g + 1)
    pitot_pressure_ratio = term1 * term2

    return BowShockResult(
        mach=M,
        nose_radius=R,
        gamma=gamma,
        body_type=body_type,
        standoff_distance=standoff,
        standoff_ratio=standoff / R,
        shock_curvature_radius=Rc,
        pitot_pressure_ratio=pitot_pressure_ratio,
        normal_shock=ns,
    )


@dataclass
class BowShockResult:
    """Result container for bow_shock() with a .plot() method."""
    mach: float
    nose_radius: float
    gamma: float
    body_type: str
    standoff_distance: float
    standoff_ratio: float
    shock_curvature_radius: float
    pitot_pressure_ratio: float
    normal_shock: dict

    def summary(self) -> dict:
        return {
            "mach": self.mach,
            "nose_radius_m": self.nose_radius,
            "standoff_distance_m": round(self.standoff_distance, 4),
            "standoff_ratio_delta_over_R": round(self.standoff_ratio, 4),
            "shock_curvature_radius_m": round(self.shock_curvature_radius, 4),
            "pitot_pressure_ratio_p02_over_p1": round(self.pitot_pressure_ratio, 4),
            "total_pressure_recovery_p02_over_p01": self.normal_shock[
                "stagnation_pressure_ratio"
            ],
            "stagnation_temp_ratio": round(1 + (self.gamma - 1) / 2 * self.mach ** 2, 3),  # T0 / T_inf
            "post_shock_temp_ratio": self.normal_shock["temperature_ratio"],                # T2 / T1
            "post_shock_pressure_ratio": self.normal_shock["pressure_ratio"],               # p2 / p1
        }

    def pretty(self) -> str:
        r = self.summary()
        extra = [
            "",
            "[INFO] WHAT THIS MEANS:",
            f"  * Shock stands off {r['standoff_distance_m']:.2f} m from nose",
            f"  * That's {r['standoff_ratio_delta_over_R']:.3f} nose radii",
            f"  * Gas just behind the shock: {r['post_shock_temp_ratio']:.1f}x hotter, "
            f"{r['post_shock_pressure_ratio']:.0f}x higher pressure than free stream",
            f"  * Stagnation temperature at the nose: {r['stagnation_temp_ratio']:.1f}x free stream (ideal gas)",
            f"  * Pitot (nose) pressure: {r['pitot_pressure_ratio_p02_over_p1']:.0f}x free stream",
            f"  * This 'air cushion' protects the vehicle!",
        ]
        return _format_result(
            f"BOW SHOCK: Mach {self.mach}, R={self.nose_radius}m {self.body_type}",
            r, extra
        )

    def plot(self, save_path: str = None, show: bool = True):
        """Visualize the bow shock shape around the body."""
        from .plot import plot_bow_shock_shape
        return plot_bow_shock_shape(self, save_path=save_path, show=show)

    def __str__(self):
        return self.pretty()


# ============================================================================
# CONVENIENCE: Run all at once for comparison
# ============================================================================
def compare_all(mach: float, deflection: float = 15, turn: float = 10,
                nose_radius: float = 1.0) -> dict:
    """Run all 4 shock types at the same Mach for comparison."""
    return {
        "normal": normal_shock(mach),
        "oblique": oblique_shock(mach, deflection, "deflection"),
        "expansion": expansion_fan(mach, turn),
        "bow": bow_shock(mach, nose_radius).summary(),
    }


def compare_all_pretty(mach: float, deflection: float = 15,
                         turn: float = 10, nose_radius: float = 1.0) -> str:
    """Pretty printed comparison of all shock types."""
    results = compare_all(mach, deflection, turn, nose_radius)

    lines = [
        f"[LAB] SHOCK COMPARISON AT MACH {mach}",
        "=" * 50,
        "",
        "+-------------+----------+----------+-----------+------------+",
        "| Type        | M_after  | p2/p1    | T2/T1     | p02/p01    |",
        "+-------------+----------+----------+-----------+------------+",
    ]

    # Normal
    n = results["normal"]
    lines.append(f"| Normal      | {n['mach_after']:>6.3f} | {n['pressure_ratio']:>7.2f} | "
                 f"{n['temperature_ratio']:>8.2f} | {n['stagnation_pressure_ratio']:>9.5f} |")

    # Oblique
    o = results["oblique"]
    lines.append(f"| Oblique({deflection}d) | {o['mach_after']:>6.3f} | {o['pressure_ratio']:>7.2f} | "
                 f"{o['temperature_ratio']:>8.2f} | {o['stagnation_pressure_ratio']:>9.5f} |")

    # Expansion
    e = results["expansion"]
    lines.append(f"| Expansion   | {e['mach_after']:>6.3f} | {e['pressure_ratio']:>7.2f} | "
                 f"{e['temperature_ratio']:>8.2f} | {'1.00000':>9} |")

    # Bow (stagnation point only)
    b = results["bow"]
    lines.append(f"| Bow(stag)   | {'~0':>6} | {b['stagnation_pressure_ratio_ns']:>7.2f} | "
                 f"{b['stagnation_temp_ratio']:>8.2f} | "
                 f"{b['total_pressure_recovery_p02_over_p01']:>9.5f} |")

    lines.extend([
        "+-------------+----------+----------+-----------+------------+",
        "",
        "[INFO] KEY INSIGHTS:",
        "  * Normal shock = strongest heating (head-on)",
        "  * Oblique shock = weaker, turns flow",
        "  * Expansion = cools & accelerates flow",
        "  * Bow shock = curved, protects blunt bodies",
    ])

    return "\n".join(lines)
