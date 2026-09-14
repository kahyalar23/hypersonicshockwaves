# 📖 ELI5 Guide: Hypersonic Shock Waves

> **Explain Like I'm 5** — No math, just concepts and analogies.

---

## 🎯 The Core Idea

**Air is springy.** When you move slowly through it, the air molecules have time to move aside gently — like people stepping aside in a hallway.

**But when you move REALLY fast (Mach 5+), the air molecules don't have time to move.** They pile up into a compressed wall called a **shock wave**.

Think of it like:
- **Walking through a crowd** → People step aside smoothly (subsonic)
- **Sprinting through a crowd** → People bump into each other, creating a jam (supersonic)
- **Driving a truck through a crowd at 100 mph** → A massive pileup forms in front (hypersonic)

---

## 🌊 The 4 Fundamental Phenomena

### 1. Normal Shock — "The Wall"
**What:** You hit the air head-on. The air slams to a stop right in front of you.
- **Analogy:** Running face-first into a wall of mattresses
- **Result:** Maximum compression, maximum heating
- **Where:** Stagnation point (nose tip of a blunt body)
- **Mach after:** Subsonic (air stops relative to vehicle)

### 2. Oblique Shock — "The Slice"
**What:** You hit the air at an angle. Like a knife slicing through butter.
- **Analogy:** Slicing a tomato at an angle vs. squashing it flat
- **Result:** Weaker compression, flow stays supersonic (usually)
- **Where:** Wing leading edges, cone tips, ramp inlets
- **Control:** Steeper angle = stronger shock

### 3. Expansion Fan — "The Spread"
**What:** The air flows around a corner that turns AWAY. It spreads out, speeds up, cools down.
- **Analogy:** Water flowing around a rock — spreads out, moves faster
- **Result:** Pressure drops, temperature drops, Mach number INCREASES
- **Where:** Nozzle exits, shoulders of vehicles, convex corners
- **Magic:** No entropy rise! It's reversible (isentropic)

### 4. Bow Shock — "The Shield"
**What:** A curved shock stands off from a blunt nose. Creates an "air cushion."
- **Analogy:** A bubble wrap layer around a fragile package
- **Result:** Hottest gas stays away from the vehicle surface
- **Where:** Capsules (Apollo, Orion, Dragon), blunt nose cones
- **Design:** Blunter = bigger standoff = better protection

---

## 🚀 Real Vehicles, Real Shock Waves

| Vehicle | Speed | Shock Type | Why It Matters |
|---------|-------|------------|----------------|
| **Orion (Artemis)** | Mach 32 → 0 | Bow shock | "Air cushion" saves the heat shield |
| **SpaceX Starship** | Mach 25 | Bow + oblique | Belly-flop uses bow shock for drag |
| **X-15 Rocket Plane** | Mach 6.7 | Oblique | Sharp nose keeps shock close |
| **SR-71 Blackbird** | Mach 3.3 | Oblique | Inlet ramps slow air for engines |
| **Hypersonic Missile** | Mach 5–20 | All of above | Complex shock-shock interactions |

---

## 🌡️ The Heating Problem

**Shock waves create HEAT.** Lots of it.

| Mach | Stagnation Temp (approx) | What Melts |
|------|-------------------------|------------|
| 5 | Very hot | Aluminum needs protection |
| 10 | Hotter than common metals can tolerate | A heat shield is essential |
| 15 | Real-gas chemistry becomes important | Perfect-gas math is insufficient |
| 25+ | Dissociation, ionization and radiation matter | Specialized CFD is required |

**That's why:**
- Blunt bodies (bow shock) — keeps hot gas away
- Ablative heat shields — burn away, taking heat with them
- Transpiration cooling — sweat like a human
- Sharp leading edges — for cruise vehicles (less drag)

---

## 📐 The Magic Numbers

### Mach Number (M)
**How many times faster than sound.**
- M < 1: Subsonic (air warns ahead)
- M = 1: Sonic (sound barrier)
- M > 1: Supersonic (shock waves form)
- M ≥ 5: Hypersonic (air chemistry changes, extreme heating)

### Mach Angle (μ)
**How narrow the Mach cone is.**
```
sin(μ) = 1/M
```
- M = 2 → μ = 30° (wide cone)
- M = 5 → μ = 11.5° (narrow)
- M = 25 → μ = 2.3° (needle-thin)

### γ (Gamma) — "Air Stiffness"
**Ratio of specific heats = 1.4 for air.**
- Higher γ = stiffer air = stronger shocks
- Changes at high temps (dissociation, ionization)

---

## 🛠️ How Engineers Use This

### For Inlets (Engines)
```
Goal: Slow air to subsonic for combustion
Method: Multiple weak oblique shocks → Normal shock
Why: Less total pressure loss = more thrust
```

### For Nozzles (Rockets)
```
Goal: Accelerate exhaust to high Mach
Method: Expansion fan around nozzle contour
Why: Converts pressure → velocity efficiently
```

### For Re-entry (Capsules)
```
Goal: Survive heating
Method: Blunt body → Bow shock → Standoff distance
Why: Shock stands off, radiative cooling, ablation
```

### For Hypersonic Cruise
```
Goal: Minimize drag, maximize L/D
Method: Sharp leading edges, careful shaping
Why: Attached oblique shocks, weak interactions
```

---

## 🎮 Try It Yourself!

Run the interactive demo:
```bash
python -m src.demo
```

**Suggested experiments:**
1. **Normal shock at Mach 7.6** (Artemis peak Q) — see the heating
2. **Oblique shock at Mach 10, 15°** — compare to normal
3. **Expansion fan at Mach 5, 10°** — see cooling!
4. **Bow shock at Mach 7.6, R=6m** — Orion's shield
5. **Compare all at Mach 10** — best overview

---

## 📚 Want the Math?

See [`formulas_simple.md`](formulas_simple.md) for:
- Where the numbers come from
- Derivations with pictures
- When each formula applies

---

## 🤔 Common Questions

**Q: Why does the bow shock stand off from the body?**
A: The air can't turn sharply enough right at the nose. It needs space to curve.

**Q: Can shock waves interact?**
A: Yes! Shock-shock interactions create extreme local heating. Designers avoid them.

**Q: What happens at Mach 30+?**
A: Air molecules break apart (dissociation), electrons strip off (ionization). Plasma forms — radio blackout!

**Q: Why not always use sharp noses?**
A: Sharp = attached shock = high heat flux at tip. Blunt = detached shock = heat spread over larger area.

**Q: Is this only for space?**
A: No! Hypersonic missiles, future airliners, even meteor entry use the same physics.

---

## 🎓 Next Steps

1. **Play with the demo** — `python -m src.demo`
2. **Run examples** — `python examples/artemis_mission.py`
3. **Read formulas** — `docs/formulas_simple.md`
4. **Modify interactive_lab.py** — try your own scenarios
5. **Generate plots** — `python -c "from src.plot import generate_all_plots; generate_all_plots()"`

---

> *"The universe doesn't care about your Mach number. But your vehicle does."*
> — Hypersonic engineer's motto
