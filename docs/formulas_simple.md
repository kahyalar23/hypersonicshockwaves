# 📐 Formulas — Simple Explanations with Pictures

> The math behind shock waves, explained visually.

---

## 🔢 Notation Cheat Sheet

| Symbol | Meaning | Typical Value |
|--------|---------|---------------|
| M | Mach number (speed / speed of sound) | 1–30 |
| γ (gamma) | Ratio of specific heats (air = 1.4) | 1.4 |
| p | Static pressure | Pa |
| ρ (rho) | Density | kg/m³ |
| T | Temperature | K |
| p₀ | Stagnation (total) pressure | Pa |
| T₀ | Stagnation (total) temperature | K |
| θ (theta) | Flow deflection angle | degrees |
| β (beta) | Shock wave angle | degrees |
| μ (mu) | Mach angle | degrees |
| ν (nu) | Prandtl-Meyer angle | degrees |
| δ (delta) | Bow shock standoff distance | m |
| R | Nose radius | m |

**Subscripts:**
- 1 = upstream (before shock)
- 2 = downstream (after shock)

---

## 1️⃣ Normal Shock — Rankine-Hugoniot

### The Physics
Air hits a wall. Conservation of mass, momentum, energy across the shock.

```
     UPSTREAM (1)           SHOCK            DOWNSTREAM (2)
   ──────────────────    ─────────    ──────────────────
   M₁ > 1                  ↑            M₂ < 1
   p₁, ρ₁, T₁              │            p₂ > p₁
   (supersonic)            │            ρ₂ > ρ₁
                           │            T₂ > T₁
                           │            (subsonic)
```

### The Formulas (γ = 1.4)

**Downstream Mach number:**
```
M₂ = √[ ((γ−1)M₁² + 2) / (2γM₁² − (γ−1)) ]
```

**Pressure ratio:**
```
p₂/p₁ = (2γM₁² − (γ−1)) / (γ+1)
```

**Density ratio:**
```
ρ₂/ρ₁ = (γ+1)M₁² / ((γ−1)M₁² + 2)
```

**Temperature ratio:**
```
T₂/T₁ = (p₂/p₁) / (ρ₂/ρ₁)
```

**Stagnation pressure ratio (total pressure recovery):**
```
p₀₂/p₀₁ = [ (γ+1)M₁² / ((γ−1)M₁² + 2) ]^(γ/(γ−1))
         × [ (γ+1) / (2γM₁² − (γ−1)) ]^(1/(γ−1))
```

### Quick Reference (γ = 1.4)

| M₁ | M₂ | p₂/p₁ | ρ₂/ρ₁ | T₂/T₁ | p₀₂/p₀₁ |
|----|----|-------|-------|-------|---------|
| 1.5 | 0.70 | 2.46 | 1.86 | 1.32 | 0.92 |
| 3.0 | 0.48 | 10.3 | 3.86 | 2.68 | 0.33 |
| 5.0 | 0.41 | 29.0 | 5.00 | 5.80 | 0.06 |
| 7.6 | 0.39 | 67.2 | 5.52 | 12.2 | 0.01068 |
| 10 | 0.39 | 116.5 | 5.71 | 20.4 | 0.00304 |
| 25 | 0.39 | 728.5 | 5.93 | 123 | ~0 |

**Key insight:** As M → ∞, density ratio → 6 (for γ=1.4), but pressure & temperature keep growing!

---

## 2️⃣ Oblique Shock — θ-β-M Relation

### The Physics
Flow hits a wedge at angle θ. Shock forms at angle β > θ.

```
           FREESTREAM (M₁)
                  ↓
                  ↓
         ┌──────────────┐
         │   WEDGE      │  ← Flow turns by θ
         │      θ       │
         └──────────────┘
              ↑
              │ β (shock angle)
              │
        ┌─────┴─────┐
        │  SHOCK    │
        └───────────┘
```

### The θ-β-M Equation

```
tan(θ) = 2 cot(β) · [M₁² sin²(β) − 1] / [M₁²(γ + cos(2β)) + 2]
```

**For a given M₁ and θ, there are TWO solutions:**
- **Weak shock** (β smaller) — what usually happens
- **Strong shock** (β larger) — needs special conditions

### Maximum Deflection Angle

For each M₁, there's a maximum θ. Beyond that → **DETACHED SHOCK** (bow shock).

| M₁ | θ_max (deg) | β at θ_max (deg) |
|----|-------------|------------------|
| 1.5 | 12° | 72° |
| 2.0 | 23° | 65° |
| 3.0 | 34° | 56° |
| 5.0 | 41° | 48° |
| 10 | 46° | 42° |
| ∞ | 45.6° | 45° |

### Downstream Properties

**Normal component of Mach:** M₁ₙ = M₁ sin(β)

Use normal shock formulas with M₁ₙ, then:
```
M₂ = M₂ₙ / sin(β − θ)
```
where M₂ₙ is downstream normal Mach from normal shock relations.

---

## 3️⃣ Expansion Fan — Prandtl-Meyer

### The Physics
Flow turns AWAY from itself around a convex corner. Infinite weak Mach waves form a fan.

```
         FREESTREAM (M₁)
                ↓
                ↓
        ┌───────────┐
        │  WALL     │  ← Wall turns AWAY by Δθ
        │      \    │
        │       \   │
        └───────────┘
              ↑
         Mach waves
         spread out
```

### Prandtl-Meyer Function ν(M)

```
ν(M) = √((γ+1)/(γ−1)) · arctan(√((γ−1)/(γ+1)·(M²−1))) − arctan(√(M²−1))
```

**In degrees (γ = 1.4):**

| M | ν(M) |
|---|------|
| 1.0 | 0° |
| 1.5 | 12° |
| 2.0 | 26° |
| 3.0 | 50° |
| 5.0 | 77° |
| 10 | 101° |
| ∞ | 130.5° |

### Expansion Calculation

```
ν₂ = ν₁ + Δθ          (Δθ = turn angle, positive)
M₂ = ν⁻¹(ν₂)          (invert the function)
```

### Isentropic Relations (No Total Pressure Loss!)

```
T₂/T₁ = [1 + (γ−1)/2 M₁²] / [1 + (γ−1)/2 M₂²]
p₂/p₁ = (T₂/T₁)^(γ/(γ−1))
ρ₂/ρ₁ = (T₂/T₁)^(1/(γ−1))
p₀₂/p₀₁ = 1.0    ← NO LOSS!
```

### Mach Wave Angles

```
μ₁ = arcsin(1/M₁)    ← Leading edge of fan
μ₂ = arcsin(1/M₂)    ← Trailing edge of fan
Fan spans from μ₁ to μ₂
```

---

## 4️⃣ Bow Shock — Billig Correlation

### The Physics
Blunt body → detached curved shock. Shape approximated by hyperbola.

```
        FREESTREAM
             ↓
             ↓
      ╭──────────╮
      │  BODY    │     δ = standoff distance
      │    R     │     Rc = shock curvature at tip
      ╰──────────╯
           ↑
           │ δ
           ↓
      ╭──────────╮
      │  SHOCK   │     Rc > R (shock is more curved)
      ╰──────────╯
```

### Billig (1967) Correlations

**Standoff distance:**
```
δ/R = A · exp(B / M²)
```
For sphere/cylinder: A = 0.386, B = 4.67

**Shock curvature radius at stagnation:**
```
Rc/R = C · M^D
```
For sphere/cylinder: C = 0.0455, D = 0.6

### Stagnation Point Properties

At the nose tip, flow is normal to shock → use normal shock with M₁ = M∞

**Stagnation pressure (Rayleigh Pitot formula):**
```
p₀₂/p₁ = [ (γ+1)²M² / (4γM² − 2(γ−1)) ]^(γ/(γ−1))
         × [ (1−γ + 2γM²) / (γ+1) ]
```

---

## 5️⃣ Mach Cone

### The Geometry

```
         OBJECT
            ●
           /|\
          / | \
         /  |  \
        /   |   \
       /    |    \
      /     |     \
     /      |      \
    /       |       \
   /        |        \
  /         |         \
 /          |          \
/___________|___________\
            μ
```

**Mach angle:**
```
sin(μ) = 1/M    →    μ = arcsin(1/M)
```

| M | μ (deg) | Cone half-angle |
|---|---------|-----------------|
| 1.5 | 41.8° | Wide |
| 2.0 | 30.0° | |
| 3.0 | 19.5° | |
| 5.0 | 11.5° | |
| 10 | 5.7° | Narrow |
| 20 | 2.9° | Very narrow |
| 30 | 1.9° | Needle-thin |

---

## 6️⃣ Stagnation Heating (Simplified)

### Total Temperature
```
T₀ = T∞ · [1 + (γ−1)/2 · M²]
```

### Adiabatic Wall Temperature (Turbulent)
```
T_aw = T∞ · [1 + r · (γ−1)/2 · M²]
```
where r = recovery factor ≈ 0.845 (turbulent, Pr = 0.72)

### Heat Flux (Fay-Riddell, Simplified)
```
q̇ ∝ ρ^0.5 · V^3 · (1/R)^0.5
```
- Higher density → more heating
- Velocity CUBED → dominant factor
- Blunter nose (larger R) → less heating per area

---

## 7️⃣ When Formulas Break Down

| Regime | Mach | What Happens | What to Use |
|--------|------|--------------|-------------|
| Perfect gas | < 5 | γ = 1.4 constant | These formulas ✓ |
| High temp | 5–12 | Vibration excitation | γ(T), equilibrium air tables |
| Dissociation | 12–18 | O₂, N₂ break apart | Non-equilibrium chemistry |
| Ionization | > 18 | Electrons strip off | Plasma models, EOS |
| Radiative | > 25 | Radiation dominates | Radiation hydrodynamics |

**For Artemis (Mach 32):** None of these simple formulas work accurately!
Real analysis uses: DPLR, LAURA, US3D (CFD codes with chemistry).

---

## 🔗 Quick Code Reference

```python
from src.shock import normal_shock, oblique_shock, expansion_fan, bow_shock

# Normal shock
ns = normal_shock(mach=7.6)
# ns['temperature_ratio'] → 12.173

# Oblique shock
os_ = oblique_shock(mach=10, angle=20, angle_type="deflection")
# os_['shock_angle_deg'] → 25.82

# Expansion fan
ef = expansion_fan(mach=5, turn_angle=10)
# ef['mach_after'] → 6.30

# Bow shock
bs = bow_shock(mach=7.6, nose_radius_meters=6.0)
# bs.standoff_distance → 2.51 m (with this simplified correlation)
# bs.plot()  # Visualize!
```

---

## 📚 Sources

1. **Anderson, J.D.** *Modern Compressible Flow*, 3rd ed. — The classic textbook
2. **Anderson, J.D.** *Hypersonic and High Temperature Gas Dynamics* — For high-Mach effects
3. **Billig, F.S.** (1967) *Shock-wave shapes...* — Bow shock correlations
4. **NACA TN 1428** (1953) — Compressible flow tables
5. **NASA SP-8077** — Aerodynamic Design Data Book

---

> *"All models are wrong, but some are useful."* — George Box
>
> These formulas work great for M < 10. Beyond that, you need CFD + chemistry.
