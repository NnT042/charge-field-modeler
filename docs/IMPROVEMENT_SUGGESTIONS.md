# Improvement Suggestions — Moving Toward Emergent Atom Stability

**Date:** 2026-12-07
**Context:** Full codebase review of the Charge Field Modeler, covering Phase 1 spin
mode, M4 field sim, M5 atom mode, calibration mode, GPU DSMC engine, and all
supporting modules. Recommendations are ranked by expected impact on the goal of
simulating small atoms that hold themselves stable **emergently** from the modeled
physics alone — no hand-tuned bonding rules, no prescribed equilibrium distances.

---

## Diagnosis: The Architecture Has Three Disconnected Engines

The project has built three separate simulation engines, each sophisticated in its
own right, but none feeding into the others:

| Engine | Where | What it does | Gap |
|--------|-------|-------------|-----|
| **Field Sim** (M4) | `field_sim.rs` + `collision_detect.glsl` | 500k–5M photons bounce off a single sphere | Collision is **specular** — no chirality dependence, no tier boundaries, no spin coupling |
| **GPU DSMC** | `gpu/dsmc/` (headless, wgpu) | Full photon gas with rough-sphere collisions, gear meshing, species tracking, body shells, intake/emission | **Not integrated into Godot** — can't be used by atom mode or the editor |
| **Atom Mode** (M5) | `atom_core.rs` | Pairwise profile-based forces (1/r² gravity + 1/r⁴ charge), velocity Verlet integration | **No individual photons** — profiles are static CSVs, not live emission. Collision physics reduced to two tuning knobs (G_q, C_q) |

The atom mode succeeds at forming H₂ bonds and holding helium together, but it does
so through **calibrated coupling constants**, not because the underlying collision
physics naturally produces those forces. You noted this in the goal: "hold themselves
stable emergently from the modeled physics alone."

The path to emergent stability runs through **unifying these engines** — making the
collision physics in the field sim rich enough that the atom-level forces fall out
as a consequence, not an assumption.

---

## Priority 1: Implement Chirality-Dependent Collisions in the Field Sim

**Status:** Not implemented. `collision_detect.glsl` uses pure specular reflection:
```glsl
vel = vel - 2.0 * vn * normal;  // bounce, no chirality check
```

**What's missing** (from PHYSICS_REFERENCE.md §5):
- **Same chirality, opposing travel** (both CW or both CCW): spins augment, energy
  transfers from linear to spin → softer bounce, photon exits slower with more spin.
  This is inverse Compton scattering.
- **Opposite chirality** (CW hits CCW): spins cancel, energy transfers from spin to
  linear → harder bounce, photon exits faster with less spin. This is Compton
  scattering.
- Exit angle deflects along the spin direction for same-chirality, against it for
  opposite.

**Why this is the #1 priority:** The current specular model gives the same bounce
regardless of chirality. That means:
- There's no mechanical route for the proton to *spin down* impinging photons and
  bleed their linear energy into spin — the core of the Faraday disc recycling model.
- There's no mechanical route for the neutron to *trap* charge via chirality
  cancellation — the basis for neutron neutrality.
- The exit angle distributions you measured (the proton's bimodal 30° bump, the
  neutron's tin-can shape) were produced by a collision model that's missing the
  primary physical mechanism Mathis describes. The profiles may change shape once
  chirality-dependent collisions are in.

**Implementation notes:**
- The GPU compute shader needs the chirality flag (already in `FieldPhoton.flags`,
  bit 0) and spin axis data (not yet in the GPU buffer).
- The CPU field sim (`tick_targeted` in `field_sim.rs`) already has chirality
  tracking — extend the ricochet logic to apply the chirality rules.
- The `rough_sphere.rs` module already has the full contact mechanics (spin
  transfer, gear mesh, edge speed) — use it as the reference for what the GPU
  shader should compute.
- The calibration mode's `apply_photon` already distinguishes chirality cases — this
  is the right model.

---

## Priority 2: Integrate the GPU DSMC Engine into the Godot App

**Status:** The DSMC engine (`gpu/dsmc/`) is fully functional but **headless only**
(wgpu, no Godot `RenderingDevice`). It has:
- Rough-sphere photon-photon collisions with spin exchange
- Gear meshing (chirality × direction sign)
- Multiple body models (disc, lane, single-shell)
- Pumped emission (bodies emit what they absorb)
- Full tally suite (absorption, escape histograms, polarization, stiffness)
- Gated validation against kinetic theory and Phase 1

**Why this matters:** The DSMC engine is already the correct physics model. It has
everything the field sim needs but doesn't have: real photon-photon collisions with
spin, species tracking, body intake/emission, and configurable exchange rules. The
gap is purely plumbing — it doesn't run inside Godot.

**Implementation options:**

**Option A: Port DSMC to Godot's RenderingDevice (recommended).** The DSMC shaders
are WGSL (`dsmc_common.wgsl`, `dsmc_inject.wgsl`, `dsmc_move.wgsl`, etc.). Godot 4's
`RenderingDevice` accepts GLSL via `#[compute]` shaders, not WGSL. Two paths:
1. Translate the WGSL to GLSL compute shaders manually (the DSMC pipeline is ~5
   kernels: inject, move, sort, gather-bin, collide). The logic is self-contained.
2. Use the existing wgpu harness *alongside* Godot — run DSMC in a separate thread,
   pass photon buffers to Godot via shared memory or IPC for rendering only. This
   avoids the shader translation but adds complexity.

**Option B: Keep the field sim as a visualization layer, run DSMC headless for
physics, and feed DSMC results (density fields, emission profiles, coupling
constants) into the atom mode.** This is lower-effort but keeps the engines
disconnected.

**Decision criteria:** Option A if you want a single integrated sim where you can
watch photons collide in real time while the atom mode pulls forces from them.
Option B if you primarily want the calibration numbers to feed atom mode and don't
need live photon rendering in the atom-building view.

---

## Priority 3: Feed Calibration Mode Results Back into Atom Mode

**Status:** The calibration mode (`calibration.rs`) measures exactly what the atom
mode needs but the measurements aren't connected:

- **Gear ladder efficiencies** are measured and locked (`GEAR_LADDER_PROTON = 1/16385`
  etc.) — these govern how much spin energy a photon transfers per hit.
- **Axial gear lanes** are measured and locked (`AXIAL_GEAR_PROTON = (0.636, 1.0)`
  etc.) — these govern pole-axis torque per caught photon.
- **Outer-spin equilibrium rate** is measurable — the rate that `outer_spin`
  settles to under a standard field density.
- **Linear drift per unit field** is measurable — how far and how fast a proton
  moves under a given photon density.

**Why this matters:** The atom mode's coupling constants (`g_q`, `c_q`, `intake`,
`vortex`, `drag`, `torque`, `corot`, `stream`) are currently hand-tuned through the
`Couplings::default()` block, calibrated by eye against the test battery (H₂ bond
distance, electron capture radius, alpha stability). The calibration mode can
**derive** several of these from collision physics instead:

- `intake` (polar absorption strength) ← axial gear lane measurements
- `torque` (alignment stiffness) ← measured pole-axis torque per hit × field density
- `drag` (linear damping) ← measured linear impulse per hit × field density
- `corot` (spin-orbit coupling) ← gear ladder efficiency

**Implementation:** Add a `Couplings::from_calibration(field_density, particle_type)`
constructor that reads the locked calibration constants and computes coupling values
purely from collision physics. Then run the M5 test battery against these derived
values instead of the hand-tuned ones. If the tests pass, the atom mode's stability
is emergent. If they don't, the gap tells you exactly which collision rule needs
adjustment.

---

## Priority 4: Replace Static Emission Profiles with Live DSMC Output

**Status:** Atom mode particles have static `EmissionTable` profiles loaded from CSV
files measured once in the Phase 1 field sim (session 22, 2026-05-24). These profiles
depend on the collision model that produced them (specular bounce, no chirality
dependence).

**Why this matters:** Once you implement chirality-dependent collisions (Priority 1)
and/or integrate DSMC (Priority 2), the emission profiles WILL change shape. The
proton's bimodal 30° bump, the neutron's tin-can plateau, the electron's frisbee —
all were measured with the wrong collision physics. Running DSMC with rough-sphere
collisions will produce *different* histograms. Those are the correct ones to feed
into the atom mode.

**Implementation:**
1. Run DSMC with a single proton in pump mode, collect the exit angle histogram.
2. Export it as a new `EmissionTable` for the atom mode's proton profile.
3. Repeat for neutron and electron.
4. Run the M5 test battery with the new profiles. If bonds still form with the same
   coupling constants, the profiles are robust to collision model changes (which
   would be a strong validation). If not, the hand-tuned couplings were compensating
   for profile errors — adjust them down from the calibration measurements.

---

## Priority 5: Unify the Collision Model Across All Three Engines

**Current state:** Three different collision models:
1. **Field sim:** Specular sphere reflection (CPU + GPU shader)
2. **DSMC:** Rough-sphere with spin exchange, gear mesh, configurable exchange rules
3. **Atom mode:** No collisions at all — pairwise profile-based forces

**Goal:** One collision model, one source of truth. The DSMC rough-sphere model
(`rough_sphere.rs` + `dsmc_collide.wgsl`) is the most physically complete — it
handles spin, mass, radius, normal restitution, tangential restitution (the
"gear" behavior), and conserves energy when both restitution coefficients are ±1.

**Path:**
1. Port rough-sphere collision into the field sim's GPU compute shader (replacing
   `collision_detect.glsl`'s specular reflection).
2. Add per-photon spin state to the field sim's `FieldPhoton` struct (currently
   missing — there's no spin axis or spin speed, just a chirality flag).
3. Introduce multi-tier collision detection: a photon entering the proton's
   baryon-tier shell should interact with the x, y, z spin levels, not just
   bounce off a single radius. The `baryon_shells.rs` module provides the
   normalized geometry for this.

---

## Priority 6: Multi-Tier Collision Detection for Baryons

**Status:** `collision_detect.glsl` checks against one sphere (`base_solid.xyz` with
`base_solid.w`). The `baryon_shells.rs` module computes four nested shell regions
(levels 9–12) with their own rotation centers, radii, and tangential velocities —
but nobody uses them for collision detection.

**Why this matters:** A photon hitting the proton shouldn't just bounce off the
outer radius. It should penetrate through the z-spin shell, possibly interact with
the y-spin shell, hit the x-spin shell, and so on. Each tier has its own tangential
velocity (from the spin), and the chirality interaction at each boundary determines
whether the photon is deflected, channeled, or passes through. This multi-tier
interaction is what produces the equatorial emission disc and the polar intake
tunnel — the defining features of the proton as a "Faraday disc."

**Implementation:**
- In the GPU shader: for each photon within the outermost shell, descend through the
  nested shells. At each boundary, compare chirality with the shell's tangential
  velocity direction. Apply the chirality-dependent collision rules (Priority 1).
- The billed-loop hitbox (`hitbox.rs`) already bakes the multi-level geometry into
  a polyline with per-point orientations — this could be uploaded to the GPU as
  a collision mesh instead of a single sphere.

---

## Priority 7: Enforce Pi=4 Kinematics in Energy and Collision Computations

**Status:** The project correctly uses geometric π (2πr) for wavelength display and
kinematic π (8r) for the energy formula. BUT: the **collision model** uses geometric
geometry (specular reflection normal, distance calculations). Per Mathis, the photon's
tangential velocity is computed from kinematic circumference (8r), not geometric (2πr).
This affects:

1. The effective edge speed of a spinning shell (`v_edge = ω * radius` with
   geometric π vs `v_edge = ω * 4r/π` or some equivalent). The rough-sphere module
   uses `edge_speed = |w| * R` (geometric) — this may need the π=4 correction.
2. The collision contact normal sampling: Mathis argues edge hits are tangential,
   not head-on. The DSMC engine already biases toward glancing hits (`arp.pdf`),
   but the field sim doesn't.

**Implementation:** Audit the collision code for places where geometric and kinematic
circumference should be distinguished. The `PHYSICS_REFERENCE.md` §"Pi=4" section
is clear about when each applies.

---

## Priority 8: Ambient Field Calibration — "Standard Temperature and Pressure"

**Status:** The ambient charge field parameters (photon ratio 2:1, density, net
direction) are configurable but not calibrated to any physical standard. The DSMC
engine has a `photon_fraction` and `n_a` (ambient photon number density) but no
mapping from "room temperature" to those values.

**Why this matters:** Every experiment — H₂ bond strength, electron capture radius,
alpha stability — depends on the ambient field density. Without a calibrated
"standard conditions" setting, you can't say whether a bond that forms at one density
would hold at another.

**What Mathis provides:**
- Earth surface charge ratio: ~2:1 photons to antiphotons (PHYSICS_REFERENCE §5)
- Earth atmospheric charge pressure: 0.00955 m/s² (atmo.html)
- The charge field is ~19× the mass of baryonic matter (bbody.pdf)
- Proton recycles ~19× its own mass per second in charge (bbody.pdf)

**Implementation:**
1. Compute the photon number density that gives 0.00955 m/s² of charge pressure
   (using the measured impulse per hit from calibration mode).
2. Fix that as the "room temperature" preset.
3. Allow a temperature slider that scales the ambient density (higher temp = more
   photons = more collisions = more energetic bonds).

---

## Priority 9: Verlet to Leapfrog — Eliminate the "Speed Limit" Hack

**Status:** The atom mode's `compute_foress` includes velocity damping terms (`drag`,
`doppler_clamp`, etc.) and a speed limit that caps particle velocity. These are
phenomenological fixes for instability, not physics.

**Why this matters:** A simulation where particles need artificial damping to stay
stable isn't demonstrating emergent stability — it's demonstrating numerical
stabilization. The velocity Verlet integrator is symplectic (good), but the force
model includes non-conservative terms (drag, speed clamping) that mask whether the
underlying conservative forces (gravity + charge) actually produce stable orbits.

**Investigation:**
1. Run the M5 test battery with `drag = 0`, `doppler_amp = 0`, speed limit
   removed. Which scenarios still pass? Which blow up?
2. For the ones that blow up: is the instability physical (the force model genuinely
   can't bind the particles) or numerical (the integrator needs a smaller timestep)?
3. If physical: the force model is missing a term. The most likely candidate is
   **intake suction** — the polar vortex that pulls charge (and nearby particles) in.
   This term is in the force model (`intake` coupling) but may need re-calibration
   from the DSMC measurements.
4. If numerical: adaptive timestep (already designed in M5_ATOM_BUILDING_PLAN.md
   §"Impleentation") needs to be implemented.

---

## Priority 10: Complete the GPU → CPU Readback Pipeline for Live Field Sim

**Status:** The field sim currently runs collision detection on the CPU (`tick_targeted`
in `field_sim.rs`). The GPU compute shader pipeline (update → collide → sum) exists
in the `shaders/compute/` directory but is **not used**. The `tick_targeted` function
processes ricochets and exit detection entirely on the CPU.

**Why this matters:** The CPU field sim is limited to ~1,000-10,000 photons (the
ricochet model). For statistically meaningful emission histograms, you need millions
of photon hits — that requires the GPU. The GPU shaders exist but need to be:

1. Updated to include chirality-dependent collision logic (Priority 1)
2. Wired into the Godot `RenderingDevice` dispatch loop
3. Given a readback path for collision statistics (currently the impulse sum shader
   only returns net impulse, not per-hit angle/chirality data)

The DSMC engine already does all of this headless. The field sim's GPU pipeline
should converge with the DSMC pipeline rather than developing independently.

---

## Priority 11: Neutron Decay as an Emergent Collision Statistic

**Status:** The calibration mode has the scaffolding for this (`calibration.rs` line
17: "can we reproduce the ~15-minute decay as an emergent collision statistic?") but
no implementation.

**Why this matters:** If a neutron, placed in a standard ambient field with its
outer-spin driven by collisions, eventually decays (outer-spin drops to zero, or
the spin state spontaneously flips to a proton state), that's a strong validation
that the collision model captures the physics. If it doesn't decay, either the
collision rate is wrong, the spin coupling is wrong, or the neutron's baked-loop
geometry (L11 kite swung by L12 orbital) doesn't produce the right vulnerability
to field photons.

**Implementation:**
1. Place a neutron particle in the calibration sandbox with pump-mode DSMC.
2. Track `outer_spin` over long runs. Does it drift? In which direction?
3. Track the spin state signature — does it ever spontaneously switch to a proton
   state (one of the four proton chirality patterns from `maze.rs::MATHIS_TABLE`)?
4. Measure the mean time to decay and compare to the known ~880s free neutron
   lifetime. The absolute number will depend on field density calibration (Priority
   8), but the ratio of proton lifetime to neutron lifetime should match.

---

## Priority 12: Water and Ammonia — The First Compound Molecules

**Status:** M5_ATOM_BUILDING_PLAN.md lists simple molecule tests (H₂O, NH₃) as
the only remaining Phase 2c todo. The nuclear presets for oxygen and nitrogen are
already built (`atom_core.rs` preset builder).

**Why this matters:** Water and ammonia are the simplest molecules with non-trivial
geometry (bond angles, not just bond lengths). If the charge-field force model
produces the correct H-O-H angle (~104.5°) and H-N-H angle (~107°) from the
emission profiles alone, that's a strong validation. If it doesn't, the discrepancy
points to missing terms in the force model (likely: through-charge flow between the
oxygen's stacked alphas, which the `charge_flwo.rs` module is designed to model).

**Implementation:**
1. Spawn an oxygen preset + two hydrogen atoms (water) or nitrogen preset + three
   hydrogen atoms (ammonia).
2. Let them settle. Measure the bond angle.
3. Compare to known values.
4. If angles are wrong, enable the through-charge flow force terms
   (flow_tention, flow_align, flow_suction — currently shipping at 0) and see
   if they correct the angles. This would ground the flow model in a measurable
   prediction.

---

## Priority 13: Remove the Field Sim / Atom Mode Split

**Long-term architectural goal.** Currently, the field sim (Phase 1) and atom mode
(Phase 2) are separate modes you switch between with Tab. The field sim shows one
particle's internal spin structure with field photons bouncing off it. The atom mode
shows multiple particles interacting through profile-based forces.

The end state should be: **one simulation** where multiple particles exist, each
with its own DSMC photon gas, with forces between them computed from the photon
populations themselves (not from static profiles). Each particle's field photons
collide with other particles' photon gases, producing emergent charge repulsion,
gravity-like net motion, and polar intake channeling.

This is essentially what the DSMC engine was built for — multi-body photon
gas simulations. The path:
1. DSMC multi-body support (engine already has `BODY_COUNT` configs, the p-n-p
   stack models)
2. Free-body dynamics (bodies move and rotate under photon impulse — the calibration
   mode already has this for single bodies)
3. Merge the rendering: Godot shows the 3D photon cloud and the particle mesh,
   driven by live DSMC state rather than precomputed profiles

---

## Priority 14: Spatial Partiitioning for Multi-Particle Field Sims

**Status:** The project design document (M4 §"Open Questions" #4) flags this as
needed for M5. It's not implemented anywhere.

**Why this matters:** As soon as you have multiple particles, each emitting
photons, the naive pairwise collision check is O(N_photons × N_particles). For N
particles with M photons each, that's O(N²M²) — infeasible. A spatial hash or
octree brings this to O(NM × log N).

**Implementation:** This is needed before Priority 13 (unified sim) can work at
scale. The DSMC engine already has cell-based sorting for photon-photon collisions;
extending it to photon-body collisions is straightforward. The Godot side needs
a GPU-friendly spatial structure (likely a uniform grid since photon wavelengths
are uniform).

---

## Lower Priority / Longer-Term

### 15. Electron Orbital Mechanics

The current atom mode models electron capture at the proton's pole. The electron
orbits at r≈1.3 with θ≈11° (the wall-riding orbit from `hydrogen_orbit_stable_long_run`).
This matches Mathis's picture (diatom.pdf: electron at nuclear boundary, pole orbit).

But the calibration mode models the electron differently (L8 loop + L9 precession,
like the proton's L12+L13 but smaller). Understanding how the electron's emission
pattern (fat frisbee at ±42° from equator) interacts with the proton's polar intake
is essential for getting the capture distance right without hand-tuning.

### 16. CPU → GPU Position Computation

The spin stack position computation runs on the CPU (path_trace.rs records
`compose()` positions). For M4 milestone: GPU-accelerated position computation for
real-time baryon visualization. This is a performance optimization, not physics —
important for interactivity but not for correctness.

### 17. Star Furnace Mode

M5_ATOM_BUILDING_PLAN.md §"Star furnace mode" — crank ambient pressure to stellar
levels and watch whether free nucleons spontaneously fuse (lock their axial charge
streams together). This is a stretch goal that tests whether the force model's
attactive terms (intake, channeling, flow tension) are strong enough to overcome
charge repulsion at close range. DSMC + free-body dynamics (Priorities 2+13) are
prequisites.

### 18. Bond Detection and Display

M5 Phase 2d todo: automatically detect when particles are in a bound state and
highlight them. This is a visualization feature, not physics, but it's important
for making the simulation interpretable — especially when testing whether
"stability emerges from the modeled physics alone."

---

## Summary: The Critical Path

```
1. Chirality-dependent collisions in field sim
         │
2. Integrate GPU DSMC into Godot
         │
3. Feed calibration measurements → atom mode couplings
         │
4. Replace static emission profiles with live DSMC output
         │
5. Unify collision model (DSMC rough-sphere everywhere)
         │
6. Multi-tier collision detection for baryons
         │
7–14. Pi=4 audit, ambient calibration, damping audit, GPU readback,
      neutron decay, water/ammonia, unified sim, spatial partitioning
```

Priorities 1–6 form **the critical path** to emergent stability. Each one removes
a hand-tuned or simplifying assumption and replaces it with physics that "falls
out" of the collision model. At the end of this path, the atom mode should produce
stable hydrogen atoms without hand-tuned couplings — the forces would come from
DSMC-measured collision statistics.

Priorities 7–14 are important but either depend on 1–6 being done first or are
validation/calibration tasks that confirm correctness rather than changing the
fundamental physics.

---

## What NOT to Change

These parts of the codebase are working correctly and shouldn't be touched
during this iteration:

- **Spin stack engine** (`spin_stack.rs`): The quaternion composition, level
  activation, position/orientation computation, ghost spheres, path tracing, and
  all 14 tests. This is the foundation — everyting else builds on it.
- **Baked-loop hitbox** (`hitbox.rs`): The lossless bake (levels 1..L at ±c, one
  period sweep) is matthematically exact and verified by tests. The proton/neutron
  split (presession vs orbital swing) is the correct geometry.
- **Maze module** (`maze.rs`): Verified against Mathis's 16-state table. The
  emission path through stacked spins is correct.
- **Rough-sphere collision** (`rough_sphere.rs`): The CPU reference and GPU
  implementation match (verified by `rs_gpu_matches_cpu_refeerence`). This is
  the correct contact mechanics for photon-photon collisions.
- **Nuclear presets** (`atom_core.rs` preset builder): The alpha-unit architetture,
  post anatomy, plug pairs, and stacking geometry are grounded in the papers
  (oxyen.pdf, graphene.pdf, deut.pdf, ammon.pdf) and verified by the stability
  test battery. Changes here need a paper citation.
- **Unit system** (`units.rs`): The natural→SI calibration anchor (charge photon
  peak at ~2 µm = 2000 nm → 1 natural unit ≈ 79.58 nm) is Mathis-sourced and
  consistent.
- **M5 test loop** (`docs/M5_TEST_LOOP.md`): The headless `cargo test` + `atom_lab`
  binary + `dev_smoke_atom.gd` pipeline is essential for validating changes without
  opening the editor. Do not break this.
- **Locked coupling constants** (`Couplings::default()`): Don't change these until
  Priority 3 (calibration → couplings) is ready to replace them with derived
  values.

---

## A Note on Scope

This document lists everything I could find. The critical path (Priorities 1–6)
is the smallest set of changes that would fundamentally improve the simulation's
physical fidelity. Priorities 7–14 are valuable but can be done incrementally.

The project is remarkably far along — the spin engine is solid, the DSMC engine
is real, the calibration measurements exist, and the atom mode has working
hydrogen. The remaining work is mostly **integration**: connecting engines that
are already built, rather than building new ones.