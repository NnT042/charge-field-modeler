# GPU DSMC Photon Engine — Design (Phase 2, step 3)

Status: design, 2026-09-27. Builds on the wgpu harness (`rust/src/gpu/`, commit 9ae82b3).
Owner decisions still open are marked **[DECISION]**; the engine implements every
option so the choice is a config flag, not a rewrite.

---

## 0. Glossary

**Simulation method**
- **DSMC:** Direct Simulation Monte Carlo. Keep many real particles in flight at
  once; each time step, move them, sort them into grid cells, and collide randomly
  chosen pairs *within the same cell* at the rate kinetic theory gives. The standard
  method for rarefied gases (Bird 1994).
- **Monte Carlo:** answering a question by sampling many random cases and counting
  outcomes.
- **Phase 1:** the existing CPU model in `recycling.rs`. It marches *one* photon at a
  time through a precomputed, frozen density field, then re-tallies the field and
  repeats until it stops changing.
- **Phantom partner:** in Phase 1, when a photon "collides", its partner's direction is
  invented from the local field's average. The partner doesn't exist, so it never
  recoils.
- **Cell:** one cube of the collision grid (0.25 body radii on a side). Only photons in
  the same cell can collide.
- **NTC:** No-Time-Counter, Bird's recipe for how many candidate pairs to test per
  cell per step so the collision rate comes out right.
- **Cross-section σ:** the effective target area a photon presents; collision rate =
  σ × density × closing speed. *Not the same σ as "3σ" below.*
- **Mean free path λ:** average distance a photon travels between collisions,
  = 1/(σ·n). The engine's main physical knob.
- **TAU (τ), optical depth:** the expected number of collisions along a given path.
  τ = 1 means a photon crossing that path collides once on average; the survival
  fraction is e^(−τ).
- **Reciprocity:** one collision involves two photons, so the rate at which A-photons
  hit B-photons must equal the rate at which B-photons get hit by A-photons.
- **Renormalise:** rescale a direction vector back to length 1, i.e. speed c.
- **Steady state:** the flow has settled, so inflow equals outflow and averages stop
  drifting.
- **Kernel (GPU):** one small program the GPU runs on thousands of items in parallel.
  "Rate kernel" (D1) instead means the formula for the collision rate.
- **Seed / salt:** the number a random-number stream starts from. Same seed = identical
  run. `CFM_SEED_SALT` gives a different, equally valid set of random draws.

**Validation**
- **Gate:** a pass/fail check the engine must pass before its physics numbers are
  trusted. It is named for the gate you pass through, not a logic gate.
  - **G0 transport:** collisions off; photons must fly, hit, cross and escape
    exactly as the CPU Phase-1 code predicts.
  - **G1 kinetics:** in a plain box of photons, the measured collision rate must match
    textbook kinetic theory.
  - **G2 single body, G3 p-n-p stack:** report-only comparisons with Phase 1, which
    are *expected* to differ once the partner is real.
- **z / "3σ" (statistics):** how many standard deviations apart two measurements are.
  Noise alone rarely exceeds 3–4; a real disagreement grows with more samples.
- **Family-wise threshold:** when you make ~100 comparisons, a few will hit 3σ by
  luck, so the gate uses 4σ.

**Mathis mechanics (as modelled)**
- **Chirality χ:** a photon's spin sense, +1 (photon) or −1 (antiphoton). A frozen
  *tag*: it says which species the photon is.
- **Spin (carried):** the photon's magnetic degree of freedom. It starts equal to χ and
  is stacked or cancelled by collisions. The magnetic observables sum this, not χ.
- **Species:** photon (χ = +1) vs antiphoton (χ = −1). Near Earth the ambient field is
  2/3 photon (`photon_fraction`).
- **Ambient vs emitted:** ambient = the background charge field flowing in from
  outside; emitted = charge a body puts out (its recycled exhaust).
- **Gears / gearing:** Mathis's picture of two spinning photons edge-hitting like cog
  wheels. Whether the cogs *mesh* decides the outcome:
  - **Augment** (they mesh): spins stack; the charge escapes normally, and is nudged
    toward the body's equatorial disc.
  - **Cancel** (they catch): spins cancel; the charge is blocked, and is nudged toward
    the nearer pole (the through-channel).
- **Mesh sign:** the number that decides augment (+) or cancel (−). Phase 1 uses
  χ₁·χ₂; D2 is about whether travel direction also enters.
- **Redirect (`cancel_redirect`):** how strongly a cancel or augment nudges the
  photon's direction toward the pole or the disc (0 = none, 1 = fully).
- **Spin transfer (`spin_transfer`):** how much of the partner's spin a photon picks up
  per collision.
- **Glancing hit:** photons hit edge to edge, almost never head-on (arp.pdf). So
  collisions mostly change direction slightly and change spin, rather than bouncing
  photons back.
- **Lane / through-lane / through-charge:** the narrow polar hole (radius 1/3 of the
  body) where charge arriving nearly along the spin axis passes straight through the
  body pole-to-pole, keeping its species and spin, instead of being absorbed.
- **Disc:** a body's equatorial emission, where ~95–99% of its output leaves.
- **Seating:** how a body sits in a stack. **PoleOn** = spin axis along the stack (the
  lane faces its neighbours; neutrons). **EdgeOn** = spin axis sideways (the disc
  fires along the stack; protons).
- **Feeder / probe / middle:** in the p-n-p stack, the two outer protons are *feeders*
  whose disc exhaust feeds the *middle* neutron. *Probe* = whichever body is being
  measured.
- **Hand-off:** charge that crosses the middle body's lane and is then absorbed by the
  far feeder, i.e. passed along the stack. It measured ~78% in Phase 1.
- **f\*:** how many times more feed the middle neutron needs for its escaping spin sum
  to reach zero (neutral). Phase 1: ~170–180× the p-n-p feed.
- **Densification:** gas piling up in and around a stack so the feed gets stronger.
  This is the mechanism that would have to supply f\*.
- **Pump mode vs forced mode:** pump = each body emits exactly what it absorbs, so it
  is an engine and intake drives output. Forced = fixed emission rate (a Phase-1
  comparison mode).
- **Intake tilt (`pole_intake_bias`):** ambient photons are steered along the pole
  axis by species (photons enter south, antiphotons north; venus2.pdf).
- **Near zone / B_MAX = 6:** the region within 6 body radii, where Phase 1 does its
  detailed bookkeeping.
- **R_D = 12:** radius of the DSMC domain. Photons crossing it outward have escaped.
- **Ricochet cap:** Phase 1's maximum collisions per photon (30).
- **Swing boost:** a small sideways kick given to emitted photons by the body's outer
  spin (0.05 c).

## 1. Why, and what Phase 1 cannot do

Phase 1 (`recycling.rs`) marches one test photon at a time through a *frozen*
collision field (an analytic density × a tallied correction), iterating the field
to self-consistency. Three limits came out of the July campaign:

1. **The partner is a phantom.** `scatter_off` samples a partner direction from the
   cell's mean direction + coherence. Only the marching photon changes; the partner is
   never updated, so no collision pushes back on the population it came from.
2. **One body owns the gas.** In `march_stack`, only `field_body` has a gas; the probe
   is a passive absorber, and the far feeder's gas is ignored. The counter-stream optical
   depth (τ ≈ 0.76 north gap) was *integrated* but never *marched* (CM-4b part [5]).
3. **Densities can't respond.** Nuclear densification — the 170–180× feed f* that
   neutrality needs — has to *emerge* from the gas piling up, and a frozen field can't
   pile up.

**DSMC** (Direct Simulation Monte Carlo, Bird 1994) fixes all three at once. It keeps
millions of photons in flight simultaneously, sorts them into grid cells each step, and
collides randomly-chosen *real pairs* within each cell at the kinetic rate. Every body
emits and absorbs, every photon is someone's partner, and densities are whatever
the flow makes them.

## 2. What carries over unchanged (the sourced rules)

All of these are ported from `recycling.rs` as-is, same constants, same sources:

| Rule | Phase-1 source | Notes |
|---|---|---|
| Emission sampler | `spawn_emitted` | Bimodal 7°/58° exit latitudes (electron single-peak), same-hemisphere sign (deviation #1), swing boost × class sign, r = 1.001, body frame → stack via `StackBody::to_stack` |
| Ambient species + intake tilt | `spawn_ambient` | χ = +1 at `photon_fraction`; direction tilted by `pole_intake_bias · χ · ẑ` (venus2/neutron) |
| Through-lane gate | `march_stack` | ρ < `THROUGH_LANE_RHO`·r, \|dir·axis\| > cos 20°, heading inward, in *that body's* frame; straight-line crossing, species and spin retained |
| Absorption | `march`/`march_stack` | any surface hit that fails the lane gate |
| Contact normal | `sample_contact_normal` | glancing-biased (arp.pdf), u = 1−(1−u₀)³ |
| Gear redirect | `scatter_off` | cancel → lerp toward nearer pole by `cancel_redirect`; augment → lerp toward the equatorial plane; in a body's local frame |
| Spin transfer | `scatter_off` | Δspin = `spin_transfer` × partner chirality, clamp ±2 |
| Speed | — | \|dir\| = c = 1 always; collisions change direction and spin only ("photon collisions affect only the spins, not c", neutron.pdf) |

The lane rule generalises from the two Phase-1 versions: a photon may cross body *i*'s
lane **unless it was emitted by body *i***. That reproduces single-body (only ambient
crosses) and stack (foreign exhaust crosses the probe) exactly.

## 3. What changes because the partner is real

### 3.1 Both photons update
One pair collision updates both members. Exchange: sample the contact normal n̂ about
the relative direction, swap normal components
(`d1' = d1 − (d1·n̂)n̂ + (d2·n̂)n̂`, and symmetrically for d2), renormalise both to
c, then apply gear redirect and spin transfer to each, using its partner's chirality.
Renormalising keeps |v| = c (a sourced constraint) at the cost of exact linear-momentum
conservation per collision. The drift is measured and reported (§9, G1).

### 3.2 One cross-section, and why Phase 1 can't be reproduced exactly
Phase 1 calibrates **two** couplings from one TAU: σ_e (ambient photons scattering off
emitted density) and σ_a (emitted scattering off ambient). In a pair engine an e–a
collision is *one* event that hits both photons, so the two rates are tied by
reciprocity (rate_e·n_a = rate_a·n_e). Phase 1's scheme is non-reciprocal: no
pair-collision engine can match it at finite TAU. This is a known, expected difference,
not a bug to tune away.

The engine's physical knob is the **far-field ambient mean free path λ** (body radii):
σ = 1/(λ · n_a,sim). Optional per-pair-type multipliers (ee, ea, aa) exist for
diagnostics only.

### 3.3 Steady state instead of iteration
The simulation time-steps a continuous flow. Ambient photons enter through the domain
boundary; bodies emit; photons leave by absorption or escape. After a warm-up of about
2 domain-crossing times, tallies are time-averaged. Self-consistency is automatic.

- **Ambient injection:** a uniform isotropic field of density n_a has an inward flux of
  n_a·c/4 per unit area through any sphere. Each step, inject
  `n_a · c · π R_D² · Δt` photons (fractional remainder carried) at uniform points on
  the boundary sphere, with cosine-weighted inward directions (then the species tilt).
  With a nonzero tilt the field is deliberately non-isotropic, as in Phase 1.
- **Emission, forced mode (Phase-1 analogue):** each body emits at the rate its near
  zone receives ambient in Phase 1, where equal photon counts meant emitted rate =
  the rate of lines with b ≤ B_MAX = `n_a · c · π B_MAX²`.
- **Emission, pump mode (v4 analogue):** each body's emission rate = its own
  absorption rate, smoothed as an exponential moving average over 50 steps (intake
  determines output; photon number conserved by the surface).

## 4. **[DECISION]** Physics choices the engine exposes

The first two are the big ones. **D2 in particular could change the neutron result.**

**D1 — Collision-rate kernel.** `Constant`: rate ∝ σ n c, blind to relative motion
(Phase 1). `Catch`: rate ∝ σ n g, with g = |d₁ − d₂| ∈ [0, 2] — the standard kinetic
rate, where co-moving photons almost never meet and head-on ones meet most. `Catch` is
the same "catch" factor `apply_photon` already uses for photon-on-particle hits
(calibration.rs, CM-2). Mathis (bright.pdf): collisions concentrate where exiting
streams meet incoming ones. *Recommend `Catch` for physics runs, `Constant` for
the gates.*

**D2 — Gear mesh sign.** Phase 1: mesh = χ₁·χ₂ (direction-blind). Mathis says the
relative direction flips it:
- grav4.pdf: *"If a photon and antiphoton are moving in the same linear direction and
  edge-hit, they spin one another down. If they meet head-to-head, they spin one
  another up."*
- halbach.pdf: *"If opposing spins (photon and antiphoton) meet from opposite
  directions, they are opposite twice, and so are the same… If same spins (photon and
  photon) meet from opposite directions, they are opposite once, so they spin one
  another down."*
- bright.pdf: photons moving the opposite way "will look like right spinners."

`DirRel`: mesh = χ₁·χ₂·sign(d₁·d₂), and the spin picked up = k·χ₂·sign(d₁·d₂). That
is the photon-photon twin of `DirRelSign`, which `apply_photon` *already* uses for
photon-particle hits (commits 663d8d8/6301db2). So today the codebase is inconsistent:
direction-aware for particle hits, direction-blind for photon-photon.

Why it matters: a neutron's exhaust (χ = −1) leaving a pole *head-on* into incoming
ambient photons (χ = +1) is a **cancel** under Phase 1 but an **augment** under
`DirRel`. The polar funnel and the magnetic-cancellation results were all measured
under the direction-blind rule. *Recommend: gates in `ChiralityOnly`, then run every
physics config under both and report side by side, before changing any Phase-1 code.*

**D3 — Whose frame the gears use.** Gear redirect ("nearer pole", "equatorial plane")
needs a spin axis. Phase 1 used the field body's. With every body owning gas, the
engine uses **the nearest body's frame**, precomputed per cell (the body whose vortex
dominates locally). Alternative: density-weighted blend. *Recommend nearest.*

**D4 — Ricochet cap.** Phase 1 caps collisions per photon (`n_ricochet` = 30). The
engine keeps a per-photon bounce counter; `cap = 0` disables it. A capped photon still
acts as a partner (its partner updates) but doesn't change itself. *Gates: 30;
physics: off (report how many photons would have hit it).*

**D5 — Far-zone ambient-ambient gate.** Phase 1 switches off aa collisions beyond
B_MAX (a uniform isotropic gas is invariant under self-scattering). The engine keeps it
as a flag, off by default: with real pairs, the far field *is* the physics and costs
nothing extra. *Gates: on; physics: off.*

**D6 — Exchange rule (added after B1).** The §3.1 swap-then-renormalise keeps
|v| = c, but G1 measured it creating or destroying **~0.30 photon-momenta per
collision** (mean |Σ drift| over both photons). That averages out in an isotropic box,
but not in directed streams, where it could fake the momentum-push observable.

A rule exists that conserves both speed c and momentum exactly. For two equal-speed
photons, the relative vector g = d₁ − d₂ is always ⟂ to the mean V = (d₁ + d₂)/2 (since
|d₁| = |d₂|). Rotating g about V by a scattering angle χ gives d₁,₂' = V ± g'/2, with
|d₁,₂'| = 1 exactly and d₁' + d₂' unchanged. The glancing bias (arp.pdf) becomes a
small-χ-biased angle distribution. `SwapRenorm` (Phase-1-like) vs `RotateRelative`.
*Recommend `RotateRelative` for physics runs: sourced constraints (speed c) and
conservation both hold, and no parameter is added.*

## 5. Geometry and discretisation

- **Bodies:** static unit spheres (R_IN = 1) at fixed centres with a seating
  (`PoleOn`/`EdgeOn`), class and chirality — `StackBody` as-is. Up to 4 bodies.
- **Domain:** sphere of radius R_D = 12 about the stack centroid. Phase 1 used 30, but
  its collisions are concentrated within ~6 radii, and a smaller sphere puts photons
  where the physics is. Escape = leaving R_D. This is a known difference, reported
  alongside results.
- **Cells:** uniform Cartesian grid, h = 0.25, over the domain's bounding cube
  (96³ = 884,736 cells). Per-cell data is precomputed once on CPU:
  - free volume V_c = h³ minus body overlap, by Monte Carlo sampling (cells fully inside
    a body are never used);
  - index of the nearest body (D3);
  - whether the cell is inside B_MAX of any body (D5);
  - the lane-gap region tag (§8).
- **Time step:** c·Δt = 0.05 (Phase 1's near-surface ds; ≤ h/5). Warm-up ≈ 2 crossing
  times ≈ 1000 steps; averaging ≥ 2000 steps.
- **Precision:** f32 absolute positions. Error ~1e-6 at |x| ≤ 12 is far below h; no
  cell-relative encoding needed at this scale.

## 6. Photon storage (48 bytes, 3 × vec4)

| Word | Contents |
|---|---|
| `a` (vec4) | pos.xyz, `id` (u32 bitcast): a unique id, used for deterministic pairing |
| `b` (vec4) | dir.xyz, spin (f32) |
| `c` (vec4<u32>) | `flags`, `bounces`, `birth_step`, spare |

`flags` bits: 0 alive · 1 kind (0 ambient, 1 emitted) · 2 species (χ: 0 → −1, 1 → +1)
· 3–4 source body · 5–8 crossed-lane mask (bit *i* = crossed body *i*) · 9–12
arrived mask · 13 collided-since-last-crossing · 14–31 spare.

A single binding caps at 2 GB, so the capacity is ≤ 44M photons. The prototype targets
10–20M. Two-buffer (SoA) splitting is deferred until needed.

## 7. One step (all GPU-resident, one submit)

1. **Inject + emit.** New photons are written at slots `[n_live, n_live + k)`: ambient
   at the boundary, emitted at each body's surface. They get unique ids from a global
   counter.
2. **Move** (one thread per slot). Advance by c·Δt. Segment–sphere test against each
   body, taking the first hit along the segment:
   - if the photon passes the lane gate, it crosses and carries on with the remaining
     step length;
   - otherwise it is absorbed and tallied, and becomes dead.
   Leaving R_D = escape: tallied, dead. Then compute `cell_of` (dead → bucket
   `num_cells`).
3. **Sort.** `CellSorter` over `num_cells + 1` buckets. It is generalised to take a
   precomputed `cell_of` from the move kernel instead of computing it from position.
   Dead photons land in the last bucket, so after gather the live photons are
   contiguous in `[0, n_live)` and no free list is needed. `n_live` = offset of the
   dead bucket.
4. **Gather.** Reorder photons into sorted order (ping-pong buffers). This keeps cells
   contiguous and memory-coherent for collide and for next step's sort.
5. **Collide** (one thread per cell).
   - Load the cell's photons; order them by `id` (small in-register or shared-memory
     sort; cells hold ~tens), so pairing doesn't depend on atomic scatter order and runs
     are bit-reproducible.
   - NTC candidate count: `M = ½·N(N−1)·σ·g_max·Δt / V_c + remainder_c`, carrying the
     fractional part in a per-cell buffer. g_max = 2 for `Catch`; for `Constant`, use
     g ≡ 1 and accept every candidate.
   - For each candidate: pick i ≠ j via the RNG; accept with probability g/g_max; apply
     §3.1 plus the D2/D3/D4/D5 rules; set the collided bit; tally.
6. **Tally readback.** Small per-step tally buffers are read back each step and
   accumulated in f64 on the CPU (§8). Density maps accumulate on GPU and are read at
   the end.

**RNG:** counter-based PCG hash of (run seed, step, photon id or cell index, draw
counter). Nothing depends on thread scheduling, so a run is deterministic for a given
seed, and `CFM_SEED_SALT` works as it does for Phase 1.

## 8. Observables (tallies)

These are per-step integer counts (u32 atomics) plus fixed-point i32 sums (scale 2¹²,
reset every step, so no overflow).

- **Per body:** absorbed count by (kind, species, source body, crossed-mask ≠ 0);
  absorbed momentum Σdir.xyz (open-field absorber force); emission count; lane
  crossings by species.
- **Escapes:** count and spin sum by source body × crossed-body mask × species × exit
  latitude band (in the source body's frame).
- **The CM-4b headline set** (for the p-n-p config), computed from the above:
  - own M/esc of the middle body;
  - through-exhaust M/esc;
  - crossings and stack escapes → the hand-off fraction;
  - momentum per absorbed;
  - the lane-shut null.
- **Counter-stream survival, measured not integrated:** of the photons that crossed
  the middle body's lane and then traversed the north gap region (tagged cells between
  the middle and far bodies), the fraction that reach the far body's surface with the
  collided bit still clear. Compare with Phase 1's integrated exp(−0.76) = 0.47.
- **Density maps:** time-averaged photon counts per cell by kind and species → n_e,
  n_a and the densification profile. That is the Phase-2 quantity: **does the stack
  pile up enough gas to close the 170–180× f\* gap?**
- **Conservation checks:** injected + emitted = absorbed + escaped + Δ(n_live), every
  step (exact integer identity); per-collision momentum drift from renormalisation.

## 9. Validation gates

The engine is not trusted for physics until G0 and G1 pass.

| Gate | Configuration | Pass criterion |
|---|---|---|
| **G0 transport** | σ = 0 (no collisions): single body; then the p-n-p stack | Must match a CPU Phase-1 march at sigma = 0 on the same geometry (emission exit-latitude histogram; ambient arrival-latitude histogram; per-body reach, lane-crossing and hand-off fractions) within 3σ statistical, every bin. Integer conservation identity exact. |
| **G1 kinetics** | Ambient-only box, no bodies, isotropic, D5 off | Measured collisions per photon per unit path = σ·n (`Constant`) and σ·n·⟨g⟩ with ⟨g⟩ = 4/3 (`Catch`, isotropic unit vectors), within 2%. Direction distribution stays isotropic. Report momentum drift per collision. |
| **G2 single body** | One proton, then one neutron, pump mode, `Constant` + `ChiralityOnly` + cap 30 + D5 on; λ chosen so TAU_in matches Phase-1 TAU = 3 | **Report-only.** Exit-band topology (proton disc vs neutron butterfly), escape fraction and spin/escaped vs the Phase-1 cell, with differences attributed (reciprocity §3.2, real partners §3.1). |
| **G3 p-n-p** | The CM-4b configurations (n alone, p-n, p-n-p, n-n-n, lane shut), same settings as G2 | **Report-only.** The headline table vs the e0dcae7 re-baseline ranges, including measured vs integrated counter-stream survival. This is where Phase 2's "probe owns gas, far feeder's gas live" first shows up. |

After G3: physics runs with D1 = `Catch`, D2 in both variants, cap off, D5 off.

## 10. Performance budget (RTX 3060, from the 9ae82b3 bench)

Per step at 20M photons (48 B):
- move: ~6 ms (bandwidth-bound; 48 B read + write);
- sort: ~25 ms (random-input worst case measured 45 ms per 20M; coherent input
  after gather should be faster);
- gather: ~6 ms;
- collide: ~10–20 ms (estimate).

That is about 50 ms per step, so 3000 steps ≈ 2.5 min per configuration. The five-config
G3 table takes about 13 min per seed. Multi-seed ranges are affordable overnight or
by halving N.

## 11. Build phases

- **B1 — engine core + G0 + G1.** `rust/src/gpu/dsmc/` (config, host orchestration,
  tallies), WGSL kernels (`dsmc_inject_emit`, `dsmc_move`, `dsmc_gather`,
  `dsmc_collide`, shared RNG/photon-layout snippets concatenated host-side, since WGSL
  has no `#include`), CellSorter generalised to take precomputed `cell_of`. Gate tests
  live under `recycling.rs`'s test module behind `#[cfg(all(test, feature = "gpu"))]`
  so they can call the private Phase-1 samplers and `march_stack` for the CPU reference.
- **B2 — observables + G2 + G3 reports** (ignored tests, CM-4b-style printout).
- **B3 — physics runs:** the D1/D2 grid on the p-n-p stack plus density maps. That
  answers whether densification closes f\*.

## 11b. B1 findings (2026-09-27)

- **Gates pass:** G0 single body, G0 p-n-p (isotropic and bias 0.5), G1 (`Constant`
  0.96%, `Catch` 0.37% rate error), and determinism.
- **Two bugs caught by G0:**
  1. The boundary injector tilted cosine-weighted boundary directions, which is only
     correct for an untilted field. It now uses the Phase-1 construction (direction
     first, then a uniform line over the ⟂ disk).
  2. The first G0 stack test let feeder *exhaust* inflate the middle body's
     lane-crossing tally against an ambient-only CPU reference. This produced a
     spurious 40σ "disagreement" that was nearly waved through as a geometry effect.
     Emission and ambient now run separately.
- **Finding:** at σ = 0 no ambient photon crosses the p-n-p middle lane in either engine.
  The feeders shadow it completely. Through-charge in the stack is entirely
  feeder-fed or collision-fed.
- **Gate statistics:** a per-bin 3σ rule over ~100 comparisons false-alarms on noise.
  The gate is now 4σ family-wise, with emission at 1M photons per side (a 4.2σ bin at
  20k fell to 1.7σ at 1M).
- **Lane rule:** a photon crosses body *i*'s lane unless it was emitted by body *i*.
  `march_stack` itself has no exclusion; the difference only matters for a body's own
  exhaust re-entering its own lane after scattering.
- **Collide RNG key** was a linear combination of (cell, step) that aliases; it is now
  hash-mixed.
- **B2 must fix first — per-cell cap.** `dsmc_collide` pairs only the first 64 photons
  (by id) while computing the collision count from the full population. In any cell
  over 64, those 64 absorb all of the cell's collisions. That is biased exactly where
  the densification physics lives.
  - Fix: one workgroup per cell, a shared-memory bitonic sort by id (≤ 1024), then the
    sequential candidate loop over the full sorted list.
  - Cells over 1024: a loud tally (refine h), never a silent cap.
  - Also D6 `RotateRelative`, pump mode exercised, the G2/G3 reports and density maps.

## 11c. B2a done (2026-09-27)

- **Collide rewrite:** one workgroup per cell, a shared-memory bitonic sort of up to
  2048 photons by id, and a candidate loop over the full cell. The pair draw is fixed
  (j = i+1 was double-weighted). Cells over 2048 print a warning every step, never
  silently.
- **G1-dense** (~300 photons per cell) passes. An aggregate rate check can't see the old
  bug (the old kernel counted candidates from the full cell, so its rate was right).
  The gate instead measures the fraction of collisions where both partners have an
  id-rank below 64: 0.045 measured vs (64/300)² ≈ 0.045 expected, where the old kernel
  gives exactly 1.
- **D6 `RotateRelative`:** the total box momentum is read back in f64 before and
  after 200 steps. Over ~530k collisions it changes by 1.0e-4 (f32 rounding) vs
  2.8e2 for `SwapRenorm`, and max ||d|−1| < 1e-5. The fixed-point drift tally has a
  resolution of only 1/4096 per collision, so it is report-only, never a gate.
- **Still to do (B2b/B2c):** pump-mode test, the full §8 observables (density maps,
  counter-stream survival), σ calibration, and the G2/G3 reports with the first B3
  table.

## 11d. B2b result + experiment queue (2026-09-27, dddcc12)

**Single-body λ sweep** (2.9M photons, 1 seed, physics defaults, `report_dsmc_steady_single_body`):
- At σ = 0, proton and neutron are identical (same emission geometry), with spin ±1.
- **Phase-1 gear rule (`ChiralityOnly`):** proton stays a disc (equatorial 0.50 → 0.64
  at λ = 1); neutron goes polar (0.81 at λ = 1) and its escaping spin swings −1 →
  +0.70 through zero. This reproduces the Phase-1 picture with real partners.
- **`DirRel`:** the proton goes polar too (0.52 polar, 0.11 equatorial at λ = 1); the
  neutron goes polar (0.49) but its escaping spin barely cancels (−0.89…−1.04).
  Both observational signatures are lost, which points to a missing ingredient
  rather than a finished verdict.
- TAU_in stays 0.006–0.1 at every λ: an isolated body cannot densify its own gas.

**E1 — emitted-photon stiffness (user hypothesis, 2026-09-27).** The disc is
squashed because emitted photons deflect as easily as ambient ones. But photons
leaving a 12-spin baryon should carry spin energy from the emission spin-up and push
through several field hits.
- **Sources:**
  - pause.html: the proton "resists the spins of the photons better because it is
    larger";
  - bottom.pdf: a stacked spin "will double its mass equivalence in any
    collision", so stiffness is quantised, m = 2^k;
  - arp.pdf caveat: larger photons "suffer more collisions" but each changes them
    less, "these two factors offset" (for energy).
- **Model:** a per-photon stiffness m in a generalised RotateRelative (unequal-mass,
  momentum-conserving, both photons still at speed c, so the stiff photon deflects
  less). Emitted photons start at m = 2^k and shed it through collisions.
  - Optional: σ ∝ size² to test the arp.pdf offset.
- **Run:** the λ sweep under DirRel, k ∈ {0,1,2,3}, with and without σ scaling.
- **Questions:** does the proton disc survive? Does the neutron's magnetic
  cancellation come back? Does the offset erase the effect?

**E1 result (824fb46): stiffness is not the missing ingredient.** Under DirRel it
only partly resists the polar squash (proton λ = 1 polar 0.52 → 0.41 at k0 = 3).
Even permanent, unshed stiffness leaves the equatorial share at 0.20 (vs 0.50
collision-free). arp.pdf size scaling sheds stiffness almost at once and makes it
worse. Neutron spin is unchanged.

**E2 — redirect ablation (the decisive one).** With `cancel_redirect = 0`, the exit
topology is **identical** in every case: ~0.14 polar / 0.37 mid / 0.49 equatorial.
This holds for proton and neutron, both D2 modes, intake tilt on or off, and
λ = 3 or 1. It is exactly the collision-free emission geometry.
- Real (glancing, momentum-conserving) collisions do not reshape where charge
  leaves.
- **Every topology effect so far comes from the gear-redirect device:** the proton disc
  sharpening, the neutron polar funnel, and the DirRel polar squash.
- That device borrows neutron.pdf's *internal* funnel and applies it to every
  photon-photon hit in the gas, keyed to the nearest body's axis. So Phase 1's
  "neutron butterfly emergent from chirality" is emergent from chirality *through an
  imposed redirect*.
- The magnetic channel does respond to collisions without the redirect:
  - ChiralityOnly neutron spin/esc −0.38 (λ = 3) → +0.97 (λ = 1);
  - DirRel neutron stays −1.0…−1.13, since head-on meets with incoming photons spin
    it *up* (grav4.pdf);
  - DirRel proton drops to 0.03 at λ = 1.
- **Open question for the user:** the redirect is the whole topology engine and needs
  a sourced replacement. The candidate is PHYSICS_REFERENCE §5's edge-hit rule:
  "same-spin deflects ALONG the spin direction; opposite-spin deflects AGAINST it",
  i.e. a sideways deflection set by each photon's spin *axis*, which the model does
  not yet carry.

**Then B2c:** the G2/G3 tables and the p-n-p stack, run under the Phase-1-equivalent
settings (known reference) and with the redirect off (no imposed funnel), in both
D2 modes.

**B2c result (G2/G3, λ = 3, 1 seed; every body emits and owns its gas).**

| p-n-p headline | S1 compat | S2 P1-gear | S3 DirRel | S4 DirRel, no redirect | Phase-1 (e0dcae7) |
|---|---|---|---|---|---|
| through M/esc | 1.34 | 1.48 | 0.91 | 0.69 | 1.46–1.51 |
| hand-off to far feeder | 77.2% | 71.5% | 74.1% | 72.3% | 77–78.5% |
| north-gap survival | 0.875 | 0.881 | 0.907 | 0.729 | ≈0.47 (integrated) |
| densification (emitted gas, 1 < r < 1.5, vs n alone) | 1.56× | 2.22× | 1.63× | 1.37× | needs ~170–180× (f\*) |
| total-sum shift, p-n-p vs n alone | 0.032 | 0.079 | 0.010 | 0.001 | — |

- **Hand-off is robust.** ~72–77% in every setting, and S1 lands on Phase 1. The far
  feeder capturing through-exhaust is geometric, not a gear effect.
- **Through-exhaust spin needs the old gear rule.** It stays high only under the
  Phase-1 gear rule; DirRel and the no-redirect setting cut it roughly in half.
- **Counter-stream survival** is ~0.88 here vs Phase-1's integrated 0.47. The
  difference is the reciprocity regime (§3.2): a pump-mode exhaust is optically thin,
  so Phase-1's TAU = 3 emitted gas does not exist here.
- **Densification is real but small.** The stack piles emitted gas up only 1.4–2.5×
  around the middle neutron, nowhere near the ~175× neutrality needs. The whole-particle
  spin sum barely moves (|shift| ≤ 0.08). In this model, stacking three nucleons does
  not deliver neutrality in any setting.
- **Caveats:**
  - `mom/abs(mid)` (0.08–0.19) averages over *all* photons the middle body absorbs
    (ambient, own and feeder). Phase-1's +0.88 was feeder photons only, so the two are
    NOT comparable until absorbed momentum is split by source.
  - p-n `surv(S)` = 0.000 under S2 is almost certainly 0/0 (no south-bound crossers).
  - The S1 lane-shut row failed its steady check (z_absorbed −4.1).
  - Single seed.


## 13. Next: photons with full mechanics (proposal, 2026-09-28)

User directive: photons get whatever state the mechanics need (spin axis, stacked
spins, precise energies); optimise later. E2 showed why: with photons reduced to
direction + scalar spin, the only thing shaping exit topology was the imposed redirect.

### 13.1 Photon state
- Position, velocity (see D7 for the speed), and **mass/size level k** (m = 2^k,
  radius ∝ 2^k; bottom.pdf).
- **Spin vector ω**: its axis is the spin axis, its sense is the chirality, and its
  edge speed is |ω|·r ≤ c.
- **Stacked levels:** when an edge speed would exceed c, the spin stacks a new level at
  2× radius instead (quant.html/half.pdf quantisation, PHYSICS_REFERENCE §2). The
  photon tier is levels 1–4 (axial, x, y, z).
- **Energy bookkeeping per level** (the §3b quantum-spin-energy formula), so
  spin ↔ linear transfer is accounted in real units.
- Roughly 96–128 B per photon. That is fine at a few million photons.

### 13.2 Contact mechanics: perfectly rough spheres
The textbook model for colliding *spinning* balls (Bryan 1894; Pidduck 1922; Chapman &
Cowling ch. 11).
- At contact, the relative surface velocity is v_rel = (v₁ − v₂) + ω₁×(r₁n̂) + ω₂×(r₂n̂).
  The impulse has a normal part (the bounce) and a tangential part (the surfaces
  grip).
- A tangential restitution β sets the grip: −1 = frictionless, +1 = perfectly rough,
  "gears that don't slip".
- Linear momentum, angular momentum and energy are conserved together, and spin ↔
  linear energy exchange happens on the tangent. This is halbach.pdf's "it happens on
  the tangent… energy has transferred from spin energy to linear".

**Why this is promising:**
- **D2 becomes derived instead of a rule.** Whether two surfaces *mesh* (tangential
  surface speeds match, little exchange) or *catch* (they oppose, hard grip) depends
  jointly on both spin senses and on relative direction. That is Mathis's "opposite
  twice = same", falling out of the geometry.
- **The sideways deflection comes for free.** "Same-spin deflects ALONG the spin
  direction; opposite-spin deflects AGAINST it" (PHYSICS_REFERENCE §5) is the
  tangential impulse; nothing needs to be imposed.
- **The redirect device can be retired**, and E2's question gets a real answer: does
  topology emerge from the mechanics?

### 13.3 **[DECISION] D7 — the speed of light in collisions**
Rough-sphere spin ↔ linear transfer changes a photon's *speed*. The sources pull
both ways:
- neutron.pdf ("collisions affect only the spins, not c") and arp.pdf ("spin changes,
  not velocity changes");
- photon.html ("c is the average speed, not the maximum… newly emitted photons may be
  going slightly over c") and halbach.pdf (repulsion is an *increase in linear
  energy*).

The options:
- **(a) Free speed:** full rough-sphere; speeds scatter about c.
- **(b) Speed pinned at c:** the linear part of the exchange is projected back to
  |v| = c, and the energy difference goes into spin (energy conserved, momentum
  approximately conserved).
- **(c) Implement both** and measure the speed spread (a) produces. If it stays
  within a few % of c, arp.pdf's picture holds either way.

*Recommend (c).*

### 13.4 Gates before physics
- **RS1:** a rough-sphere box conserves energy, linear and angular momentum.
- **RS2:** the textbook result that a perfectly rough gas equipartitions translational
  and rotational energy is reproduced (a sharp, well-known check).
- **RS3:** a two-photon collision table (same/opposite spin × co-moving/head-on)
  reproduces the sign pattern in grav4.pdf/halbach.pdf. That verifies D2 emerges and
  isn't assumed.
- **Then:** rerun E2 (single body, no redirect) and the G3 stack with the
  mechanics doing the work.

### 13.5 Built (2026-09-29): user chose D7 (c), both speed modes

**Sources pinned:**
- photon2.html: "let the tangential velocity of the spin of the photon equal c", so
  photons are born at edge speed c (`RoughParams::spin_edge0 = 1`), helical, with
  ω along +d for chirality +1 (clockwise from behind, quark.html right-hand rule).
- super.html (2013 update): a photon "stacks a second spin on top of the first because
  it cannot spin any faster on the first axis. It has reached a spin velocity of c",
  and the new spin is centred on the collision point. That is the stacking rule
  (§13.6).

**Contact law: two channels, not one.** A spinning-ball contact can grip in two ways:
- **Edge (sliding) grip `beta`:** the classical rough sphere of §13.2.
- **Twist (drilling) grip `beta_twist`:** the contact faces twist against each other
  about the line of centres. This is a pure couple, so spin is exchanged but linear
  motion is untouched. `twist_loss_to_normal` pays any energy it removes into normal
  separation (halbach.pdf: "repulsion implies a real loss of local spin… transferred
  from spin energy to linear").

**RS3 result (CPU, `rough_sphere::rs3_sign_patterns`).** The §13.2 claim that D2 falls
out of the textbook model is **wrong as stated**:
- **Twist channel:** reproduces grav4/halbach DirRel exactly. Same spins head-on catch,
  spin down and push apart; opposite spins head-on pass clean; the pattern flips for
  co-moving pairs.
- **Edge channel:** gives the **exact inverse**. Two same-helicity photons meeting
  head-on counter-rotate in the lab frame, and counter-rotating gears mesh.
- **Control:** end-over-end spin (no helicity) is chirality-blind.
- With both channels on, the edge channel dominates (about 2× larger).

So which way the gear sign goes depends on which grip photons have: an empirical
question. E3 runs all of them.

**D7 (b) had to be reformulated.** Pinning each photon's speed and booking the change
into its *own* spin ran out of spin energy:
- a κ = 0.4 sphere at edge c holds 0.2 spin vs 0.5 linear;
- 664k deficits in a 200k-photon box, i.e. energy created.

`PinnedC` is now pair-level: after the contact, both speeds go back to c and both spins
are scaled by one factor so the pair's spin energy equals what it came in with. That
matches neutron.pdf's "collisions affect only the spins, not c".
- Energy is exact by construction.
- Momentum is not: 0.9% of Σm|v| drift over ~19 collisions/photon.

**Gates (all pass, each with a control that fails):**

| Gate | Result | Control |
|---|---|---|
| RS1 CPU per collision | P, L, E exact to 1e-14 | partial grip β = 0 loses energy |
| GPU vs CPU, 5 law × D7 combos | ≤ 4e-6 per collision | wrong law (β = 0.5) differs by 0.7–5.5 |
| RS1 GPU box, Free | dE/E ~1e-6, dP ~1e-9 | β = 0 loses 82% |
| RS1 GPU box, PinnedC | dE/E 1.6e-7, all \|v\| = c to 2e-7 | — |
| RS2 equipartition | E_rot/E_lin 0.400 → 0.9996, ⟨v⁴⟩/⟨v²⟩² = 1.669 (Maxwell 5/3) | smooth spheres stay at 0.400 |

**Edge speeds exceed c constantly under edge grip.** At birth, E_rot/E_lin = κ = 0.4,
below equipartition, so edge grip spins photons *up*, and a large fraction of
post-collision edges exceed c. That is exactly super.html's stacking trigger, so
stacking is not optional under edge grip (§13.6).

### 13.6 E3: E2 rerun with the mechanics doing the work (2026-09-29)

**Setup:** `report_e3_rough_single_body`. Single body, λ = 3, pump emission, no
redirect, no spin_transfer. Runs cover 4 contact laws × both D7 modes × both
impact distributions × proton/neutron, at 2400 warmup + 2000 averaging steps, 1 seed.
- "glanc" is the RotateRelative/arp.pdf grazing skew, i.e. E2's transport.
- "geom" is the true geometric hard-sphere impact distribution: near-isotropic
  scattering, diffusive at λ = 1.

| law (glancing, PinnedC) | polar | mid | equat | proton hel/esc | neutron hel/esc | esc edge>c |
|---|---|---|---|---|---|---|
| smooth (spin inert, null) | 0.138 | 0.366 | 0.497 | +0.31 | −0.31 | 0 |
| edge grip | 0.191 | 0.400 | 0.408 | +0.02 | −0.00 | 0.40 |
| twist grip → normal | 0.137 | 0.366 | 0.497 | **+0.40** | **−0.16** | 0.43 |
| edge + twist | 0.152 | 0.378 | 0.469 | +0.03 | +0.01 | 0.40 |

- **The null reproduces.** Smooth spheres give E2's collision-free geometry exactly.
  Helicity decays to ±0.31 even with inert spin, because directions scatter while ω
  doesn't (helicity = ω·d).
- **Topology is chirality-blind in every law.** Proton and neutron rows agree to
  within 0.003 in all 32 runs.
  - Edge grip squashes both toward the pole by 5 points, via spin → linear
    tangential kicks.
  - Twist grip touches no topology at all.
  - With emission geometry identical, **the disc vs polar-funnel distinction does not
    emerge from photon-photon mechanics at a single body.** It has to come from the
    emitter: the body's own spin geometry and channelling, i.e. where Mathis puts it.
- **The magnetic channel is where the mechanics act.**
  - Twist grip preserves the majority-chirality exhaust (proton +0.40 vs +0.31
    smooth) and spins the minority down (neutron −0.16 vs −0.31). That is the 2:1
    ambient field despinning the opposite species (antimatter-instability
    reference), and it emerges from DirRel-signed twist contacts.
  - Edge grip scrambles helicity to zero for both.
- **D7.** Free-mode speeds drift down under edge grip: escaping 0.79 ± 0.27 c
  (glancing), 0.86 ± 0.28 c (geometric). Spin soaks up linear energy on the way to
  equipartition, and Free runs never pass the steady check (the gas keeps cooling).
  - Photons do not stay "within a few % of c" under a free rough-sphere law. That
    favours (b) PinnedC, or a law that doesn't pump linear into spin.
  - Twist-only Free stays at 1.05 ± 0.34 c.
- **Edge speeds above c:** 40–67% of escaping photons under edge grip; 43% under
  pinned twist, because the restore step re-inflates the pair's spin. super.html's
  stacking trigger fires constantly, so §13.7 is needed before these numbers are
  final.
- The geometric impact distribution gives the same picture with weaker effects
  (escaping helicity is 0.20 even for smooth spheres).

**G3 p-n-p stack, rough-sphere settings** (`report_g3_pnp_stack`,
`CFM_G23_SETTINGS=S5,S6`, glancing, PinnedC, λ = 3, 1 seed):

| p-n-p headline | S5 twist | S6 edge+twist | B2c S1–S4 | Phase-1 |
|---|---|---|---|---|
| through M/esc | 0.34 | 0.02 | 0.69–1.48 | 1.46–1.51 |
| hand-off | 71.4% | 67.5% | 72–77% | 77–78.5% |
| north / south survival | 0.75 / 0.77 | 0.78 / 0.80 | ~0.73–0.91 | ≈0.47 |
| densification (1 < r < 1.5, vs n alone) | 1.37× | 1.41× | 1.4–2.2× | needs ~175× |
| total-sum shift, p-n-p vs n alone | 0.007 | 0.002 | ≤ 0.08 | — |

- Hand-off and densification are unchanged by the photon mechanics. They are
  geometric/transport properties of an optically thin pump-mode stack. **Real contact
  mechanics do not close the ~175× densification gap.**
- The through-lane feed is almost pure χ+: 618 : 11 in the p-n-p. That is the feeders'
  proton exhaust.
  - Under twist grip it keeps a third of its helicity (0.34).
  - Under edge grip it is scrambled (0.02).
- A lone neutron's own exhaust is despun by the field: −0.16 under S5, ≈0 under S6.

### 13.7 **[DECISION] S1 — spin stacking accounting (proposal)**
super.html: at edge speed c, extra spin energy stacks a new level centred on the
collision point. bottom.pdf: each stacked level doubles collision mass (m, R → 2m, 2R).
The proposed event, applied after the contact whenever the outer edge exceeds c:
- The old outer level locks at edge c into a per-photon inner-energy store. Inner
  levels don't collide (neut2.pdf "collisions affect only the outer spins").
- k → k + 1.
- The new outer spin's axis is the contact torque axis n×J.

The open question is where the cost comes from. At speed c, doubling m doubles the
linear energy ½mc². Options:
- **(i) Energy-exact:**
  - The lock energy ½I/R² and the linear cost ½m_k c² are paid from the spin excess.
    A k = 0 photon needs an edge of ≥ 1.87c to afford a stack.
  - Short of that, the edge stays above c (pinned mode) or the excess goes to speed
    (free mode).
  - Momentum is not conserved at the stacking event.
- **(ii) Cap-only:**
  - The edge is clamped at c and the excess banked as inner energy; no mass or size
    change.
  - It's simple, but ignores bottom.pdf.
- **(iii) Stack without a linear cost:** the doubled mass is a collision property
  only, and energy is tallied separately. This breaks the conservation gates.

Unstacking (limat.pdf, collisions "strip" high photons down) is the reverse event and
needs a threshold. *Recommend (i) with unstacking at outer spin → 0.*

**Decided 2026-09-29 (user): none of (i)–(iii). There is no doubling cost; energy is
conserved and levels are fractional.** Built as `RoughParams::stacking`
(`rough_sphere::Stacked::restack` is the CPU reference):
- **Levels:** 0–3 (axial, x, y, z), radius 2^k, each with its own spin vector. Inner
  levels live in the photon's e/f/g words, and the record is now 112 B.
- **Collision:** only the outer level collides (neut2.pdf). Linear mass is 1 at every
  level, the contact radius is 2^k, and I = κ·(2^k)².
- **Stack:** when a collision pushes the outer edge above c, that level locks at edge c
  (keeping its axis). The excess energy starts level k+1, with its axis along the
  collision's spin kick (super.html) and its edge speed at whatever fraction of c the
  excess buys. This can repeat, up to the z-level (3); beyond that the edge stays
  above c and is tallied as `capped`.
- **Unstack:** a stacked outer level spun below 0.01c is removed. Its energy returns
  to the level below, which becomes the outer level again (limat.pdf).
- **Property:** at edge c every level holds the same energy (½κ), because mass is 1
  and I ∝ R². So a stack takes new-edge² = old-edge² − 1. Mathis's per-level energy
  table (9, 65, 1025, 16385) is *not* built in; whether anything like it emerges is a
  measurement.
- **Consequence:** a stacked photon's outer axis is generally sideways to travel, so
  its collisions carry no handedness (panel A in the grip discussion). Handedness
  survives in the locked axial level, which `b.w` now reports.
- **Grip default:** twist grip for the axial level (user, 2026-09-29, after
  distinguishing lab-frame from travel-relative "same spin").
- **Gates:**
  - CPU: energy exact through stacking, multi-level stacks, the top cap and unstacking
    (1e-15); round trip back to the axial level.
  - GPU vs CPU with stacking: ≤ 1.4e-6 on every level. The stack axis is built from
    the impulse terms, not from the f32 difference of spins before and after, which
    had tilted it by 1e-3.
  - Stacking box: dE/E ≤ 5e-7, inner levels stay at edge c.
  - Early sign: Free + edge grip drives the box to the top level (57% at L3, 207k
    capped events) as spin fills toward equipartition. PinnedC edge sits mostly at
    L0–L1.

**E3 with stacking** (glancing, λ = 3, 1 seed, `CFM_E3_STACKING=1`):

| law, D7 | polar/mid/equat (p) | same for n | hel p / n | escape levels L0/L1/L2/L3 | stacks/photon |
|---|---|---|---|---|---|
| smooth (null) | 0.138/0.366/0.497 | same | +0.31 / −0.31 | 1/0/0/0 | 0 |
| twist, PinnedC | 0.137/0.364/0.499 | 0.138/0.365/0.497 | +0.32 / −0.25 | .48/.47/.05/.01 | 0.59 |
| twist, Free | 0.138/0.365/0.498 | 0.138/0.364/0.498 | +0.24 / −0.15 | .75/.25/0/0 | 0.25 |
| edge, PinnedC | 0.279/0.400/0.321 | 0.278/0.401/0.321 | +0.04 / −0.04 | .54/.38/.07/.01 | 0.56 |
| edge+twist, PinnedC | 0.215/0.403/0.382 | 0.217/0.400/0.383 | +0.03 / −0.03 | .57/.33/.08/.03 | 0.57 |
| edge or edge+twist, Free | **runaway** | | | | |

- **Stacking is common:** about half of escaping photons carry a second level under
  PinnedC. Almost none reach L3 on a single body at λ = 3, and unstacking is rare
  (1e-4 per photon).
- **Topology is still chirality-blind** (p = n within 0.003) under every law, with or
  without stacking. Stacking strengthens the edge-grip polar squash (0.19 → 0.28,
  equatorial 0.41 → 0.32), but for both species alike. That confirms §13.6: the
  disc/funnel split must come from the emitter.
- **Twist grip keeps its magnetic asymmetry** (+0.32 / −0.25 pinned). It is weaker than
  without stacking (+0.40 / −0.16), because stacked photons collide on sideways outer
  axes that carry no handedness.
- **Free speed + edge grip is a runaway.** The stacked spin reservoir drains linear
  energy, photons slow, and the population outgrows 6M within 30–40 s. Together with
  the no-stacking Free result (0.79c), **D7 favours PinnedC** whenever edge grip is
  on. Twist-only Free stays near c (1.03 ± 0.34).

## 14. Next: a mechanical baryon on the new engine (proposal, 2026-09-29)

**Why.** Across §13 the photon gas turned out to set the *magnetic* channel (helicity),
but never the *topology*. Proton and neutron exits are identical in every contact law
while the emitter is a fixed-profile absorb/re-emit sphere. Densification also needs a
real trap. Both point at the emitter. The current bodies are placeholders: they absorb
whatever touches them and re-emit from a hard-coded latitude histogram (7°/58°, the
Spin-mode trace).

**What Mathis says the body does:**
- **pole.pdf:** "any spinning sphere will have more angular momentum at the equator
  than the poles. Given an ambient field of smaller particles (the photons) and
  permeability of the larger body by the smaller, this will create a net vector out at
  the equator and a net vector in at the poles… the photons will feel a 'negative
  pressure' at the poles and will be sucked in." Also, the greater field "will sort
  the smaller particles, sending the photons to the south pole… and antiphotons to the
  north pole".
- **rhrule.pdf:** "protons act like fans (the photons don't just channel through the
  nucleus, they channel through the individual nucleons as well)". Pole-to-equator is
  the primary channel; pole-to-pole through-charge is the neutron's primary scheme.
- **galcharge.pdf / core2.pdf:** incoming photons "gain energy by stacking on more
  outer spins" as they come in at the poles. Through-charge meeting the opposite
  stream is spun *up* (opposite twice). §13.7 stacking and the twist grip already
  carry both.
- **graphene.pdf:** the nucleus is "spun up by the ambient charge field", and emission
  leaves "like a spinning lawn sprinkler".

So the body is **permeable, spinning matter that photons pass through and collide
with.** Emission is scattered ambient, not absorbed-and-reborn charge, and the
equatorial preference should come from the radial growth of surface speed (ω×r).
Nothing imposes it.

### 14.1 [DECISION] B1 — how much of the 12-level stack is modelled
- **(a) Uniform fan.** One permeable sphere rotating rigidly about its axis at edge c.
  Photons inside collide with "body matter" at velocity Ω×r. This is the minimal
  mechanism of pole.pdf. It has no chirality structure, so proton and neutron are
  identical by construction. It is a control.
- **(b) Layered shells (recommended).** The baryon-tier levels 9–12 (axial, x, y, z)
  become four nested permeable shells at radii ⅛, ¼, ½, 1. Each moves with that level's
  *instantaneous* angular velocity, taken from `spin_stack.rs` (the same sourced
  kinematics that drives Spin mode: hierarchy, orbit radius = amplitude/2, precession).
  Each has its own chirality sign from the proton/neutron patterns in
  PHYSICS_REFERENCE §3 (each class has four listed states, e.g. proton +a+x+y+z, neutron −a−x−y+z; all four get run). A photon inside shell k
  collides with matter moving at that level's local velocity and carrying that level's
  spin. That is where proton and neutron can finally differ mechanically: the
  neutron's reversed outer z-spin meets photons the inner levels have already
  channelled.
- **(c) Full trace.** The Spin-mode swept path (spirograph capsules) at full
  resolution, with photons hitting capsule segments. This is the most literal version,
  and the old 7°/58° histogram came from it. It is heavy and time-dependent, and the
  trace at levels 9–12 is enormous relative to a photon. It is best kept as a later
  validation of (b), not the workhorse.

### 14.2 [DECISION] B2 — what a photon-body contact is
Use the same rough-sphere contact (twist grip default, PinnedC). The partner is an
infinitely massive element of the shell, moving at the shell's local velocity and
spinning with the shell's level spin. There is no new physics rule: the contact law is
the one gated in §13.
- **Alternative:** a smooth "fan-blade" deflection (tangential velocity kick only). It
  is simpler but repeats the redirect mistake of imposing the outcome.

### 14.3 [DECISION] B3 — how permeable the body is
This means how many body contacts a photon suffers crossing a shell: an optical depth
τ_body per shell. Mathis gives no number, so it is a **swept knob**:
- τ_body → 0: transparent, no channelling.
- τ_body → ∞: an opaque ball that reflects.

The prediction to test is that a window of τ_body produces pole-in / equator-out with
proton ≠ neutron. We report how wide that window is, never a best fit.
- Possible later anchor: the charge-recycling rate (19× mass/s,
  reference_charge_recycling_rate) as a throughput constraint.

### 14.4 [DECISION] B4 — does the body feel the photons (back-reaction)
- **(a) Driven (recommended first):** level spins are held fixed (steady state, "spun
  up by the ambient field"). The net torque and force the photons exert are tallied
  per level. A consistent model should show the torque roughly balancing, which is a
  check rather than an input.
- **(b) Free:** levels gain and lose angular momentum from hits, and the body can
  drift. This is the free-drift focus particle from the backlog, and the natural step
  after (a).

### 14.5 What goes away, what stays
- **Retired:** pump mode, the absorb/re-emit emission histogram, the through-lane gate
  (`lane.x`, cos 20°). Through-charge must now *emerge* as photons crossing pole to
  pole, and the neutron's "primary scheme" is a prediction.
- **Kept:** the ambient injector, the DSMC photon gas (§13 mechanics + stacking), and
  every observable (exit bands, helicity, survival, density maps, absorbed momentum
  → now "momentum delivered to the body").
- **Gates first:**
  - **BG0:** a transparent body (τ = 0) leaves the ambient field untouched (flux and
    isotropy match G0).
  - **BG1:** in a non-rotating opaque body, spin and linear momentum given to the body
    balance the photons' change (conservation across the body boundary).
  - **BG2:** under the uniform fan (a), photon angular momentum about the axis is
    delivered in the rotation sense, and the equatorial exit excess grows with τ
    (pole.pdf's mechanism, measured).
  - **BG3:** mirror symmetry. Proton vs anti-proton (all signs flipped) in a mirrored
    field gives mirrored results.
- **First physics run:** single proton vs neutron under (b). Does topology split? Does
  a neutron pass pole-to-pole? What exit latitudes appear (compare 7°/58° and the
  30°-cone claim), and does the stack densify?

### 14.6 Decided (user, 2026-09-29) and the build plan
- **B1 = (b) layered shells** to start. The user added a planned detour: rebuild
  Spin-mode tracing (option c) on the new mechanics and rerun its histograms, for
  comparison.
- **B2 =** the same rough-sphere law. **B3 =** sweep τ_body. **B4 =** driven body
  first.

**Kinematics, reused exactly from `spin_stack.rs`:**
- Levels 9–12 have amplitudes 64 / 128 / 256 / 512 (`types::level_amplitude`),
  normalised so level 12 = the body radius 1. That gives ⅛, ¼, ½, 1.
- Level 9 is a *precession* (rotates in place about local Z, orbit radius = its
  amplitude). Levels 10–12 are orbital (X, Y, Z spins, orbit radius = amplitude/2).
  At c, the angular rates are 8, 8, 4 and 2 per unit time.
- **Shell regions are the Spin-mode ghost spheres.** Level k's sphere (radius
  amplitude_k) is centred where the levels outside k put its frame origin, so shells
  nest off-centre, each touching the next from inside. A photon belongs to the
  innermost shell containing it.
- **Matter velocity in shell k:** V(x) = Σ_{j≥k} ω_j × (x − o_j). Here ω_j is level
  j's world angular velocity (its local axis carried by the levels outside it), and
  o_j is its rotation centre (its frame origin). This is exact for nested rigid
  rotations, and a CPU gate checks it against finite differences of the composed
  motion.
- **Chirality:** each level's sign ±1 sets its rotation sense. The four proton and
  four neutron patterns (PHYSICS_REFERENCE §3) all get run.

**Body contact:**
- A photon inside the body meets body "grains" at rate τ_body·|v − V(x)|.
- The contact normal is sampled like photon-photon contacts.
- The grain is infinitely massive, moves at V(x), and has no spin of its own. Its
  spin at photon scale is negligible, because Ω·R_photon ≪ c.
- The contact law is the same `ContactLaw` (§13), with D7 PinnedC or Free.
- Consequence: level chirality enters **only through the direction of the matter
  flow V**. The photon's own spin couples to it through the grip.

**Engine changes:**
- `BodyModel::{Absorber (legacy), Shells{tau_body}}`.
- In Shells mode bodies are transparent regions with no absorption and no emission.
  All charge is scattered ambient.
- New per-body tallies:
  - entries;
  - exits after ≥1 contact;
  - entry and exit latitude histograms;
  - contacts per passage;
  - pole-to-pole passages;
  - helicity by exit band;
  - momentum and angular momentum delivered to the body (driven-body torque check).

**Gates:**
- the kinematics finite-difference gate;
- GPU contact vs CPU mirror;
- BG0 transparent;
- BG1 non-rotating body conserves photon energy, and delivered momentum balances;
- BG2 uniform fan gives angular momentum in the rotation sense;
- BG3 mirror symmetry.

### 14.7 First results (2026-09-29, fd00989 + report_b_shell_single_body)

**Setup:** single body, all 4 proton + 4 neutron sign states, λ = 3, PinnedC,
stacking on, 1600 averaging steps, 1 seed. The isotropic-crossing baseline is
polar 0.134 / mid 0.366 / equatorial 0.500.

Contacted-exit bands:

| body-contact law | τ_body | polar | mid | equat | p vs n |
|---|---|---|---|---|---|
| twist | 1 | 0.108 | 0.348 | 0.543 | identical |
| twist | 4 | 0.101 | 0.355 | 0.543 | identical |
| twist | 64 | 0.119 | 0.381 | 0.500 | identical |
| **edge** | **1** | **0.042** | **0.169** | **0.789** | identical |
| edge | 4 | 0.074 | 0.321 | 0.605 | identical |
| edge + twist | 1 | 0.044 | 0.179 | 0.777 | identical |

- **The disc emerges mechanically under edge grip.** With nothing imposed (no
  emission histogram, no redirect), photons scattered by the spinning shells leave
  79% equatorial and 4% polar at τ_body = 1, vs 50% / 13% for an isotropic crossing.
  That is pole.pdf's sprinkler, measured.
  - It weakens as the body gets opaque (τ = 4: 60%) and is gone by τ = 64.
  - Twist grip against a non-spinning grain gives only a weak lean (54%).
- **Proton and neutron are identical in every run.** The torque's sign follows the
  outer z-level; nothing else depends on the sign pattern. The species-split intake
  (bias 0.5) changes nothing either.
- Exiting helicity is ≈ 0 and pole-to-pole passage is ≤ 4% for both.
- **Why they are identical:** in this model body handedness enters only as the
  direction of the matter flow V(x). The outer z-level dominates V because the flow
  speed grows with radius. Reversing a flow field gives the same scattering statistics
  unless something in the photons prefers one sense. The photon's own helicity could
  do that, but a few contacts scramble it to ≈ 0 before it matters. The body and the
  photon never exchange *handedness* information in a way that survives.
- **Open (user):**
  - (i) Should photon-body contacts use edge grip (the sprinkler) while photon-photon
    contacts keep twist grip (the DirRel table)?
  - (ii) Where should body handedness enter mechanically? Candidates:
    - grains that carry the level's spin (twist grip against a spinning face, so
      chirality-matched photons pass and mismatched ones catch);
    - level-resolved contact rates;
    - the neutron's "returns with reversed spin" as a real mechanism.

### 14.8 Spinning grains + separate body law (2026-09-29, 43dba30)
- **Built:** `RoughParams::grain_edge`. Body grains spin with their shell (axis =
  the shell matter's total angular velocity, edge speed c). The twist grip acts on
  the *relative* spin, so a matched photon meshes, and a mismatched one is locked to
  the grain's sense, i.e. reversed (the neutron.pdf "returns with reversed spin"
  mechanism, per contact). `RoughParams::body_law` separates the photon-body law
  from the photon-photon one. GPU == CPU to 2e-6.
- **Result: proton == neutron still, in all 48 runs** (3 body laws × τ 1, 4 × 8
  states), with grain spin on.
- **Correction to §14.7:** the emergent disc comes from the **photon-photon edge
  grip**, not from the body-contact law (τ = 1, grain 0, contacted-exit bands):

| photon-photon | photon-body | polar | mid | equat |
|---|---|---|---|---|
| twist | edge | 0.101 | 0.342 | 0.557 |
| edge | twist | 0.041 | 0.149 | 0.810 |
| edge | edge | 0.043 | 0.171 | 0.786 |

  Under edge grip the gas carries stacked, spinning photons, and those interact with
  the moving shells very differently from twist-grip photons. The mechanism is not yet
  diagnosed; next diagnostics are the level distribution at entry and contacts by
  level. Spinning grains with an edge body law *remove* most of the disc (0.53).
- **Why p and n stay identical, structurally:**
  1. **Volume.** The inner levels' shells are small: level 11's region is ⅛ of the
     body volume, level 10's 1/64, level 9's 1/512. So the outer z-level sets the
     matter flow almost everywhere, and proton +a+x+y+z and neutron −a−x−y+z share
     the outer z-sense.
  2. **Symmetry.** In an isotropic ambient field, a body whose every level is
     reversed (proton state 1 vs state 0) is statistically a rotated copy. Photon
     helicity (a pseudoscalar) can only tell them apart if the body has a
     pseudoscalar property coupling to it. Relative level senses (ω_i · ω_j) are
     scalars, so p vs n is a *scalar* structural difference: inner levels co- vs
     counter-rotating with the outer one. That must show up through the inner
     shells' own flow, and in a volume-filling model hardly any photons sample it.
- **Implication for the next step (user, 2026-09-29: "stop and think about using
  what we find to build a new spin trace"):** the p/n difference lives in the inner
  levels, which a volume-averaged shell model under-weights. The Spin-mode trace
  (option c) resolves exactly where the inner levels' matter is at each instant, and
  photons that reach it (through the polar channel) are the ones that can see the
  difference. That makes the trace rebuild the natural next test, not just a
  cross-check.

## 15. New spin trace: the instantaneous ball (2026-09-29)

User decisions:
1. **Targets:** try both and compare. Instantaneous ball vs the §14 smeared shells.
2. **Levels:** start with levels 1–8 as one spherical base particle (the electron-tier
   ball, as in the earlier papers), traced through levels 9–12. Go deeper if results
   say a factor is missing. The user notes the tiers look fractal.
3. **Pole-to-pole:**
   - A perfectly axial photon flies through untouched, but that is rare.
   - Watch whether the entry angle to the pole is steep enough to brush the "donut"
     wall.
   - Watch how often a shallow (potential through-exiting) photon has a photon-photon
     hit inside the envelope that pushes it into the wall it was angled away from.
     That could be tied to the neutron's charge suppression.
4. **Time scale:** hits only on the instantaneous location of the real body, never a
   swept volume. Misses must stay in the simulation, because they hit each other.

**Model:**
- **The ball.** Levels 1–8 collapse to a ball of radius amplitude₈/amplitude₁₂ = ⅛.
  That is exactly §14's core shell: centre o₉ (where levels 10–12 carry the level-9
  frame origin).
  - Centre velocity: V_c = Σ_{j≥10} ω_j × (o₉ − o_j).
  - Spin: Ω_b = Σ_{j≥9} ω_j. Level 9's own precession spins the ball in place.
- **All other matter is gone.** Levels 9–12 are *motion*, not material. The envelope
  (level-12 ghost, radius 1) is used only for passage bookkeeping.
- **Continuous collision.** The CPU uploads 9 ball keyframes per step (centre, V_c,
  Ω_b at 8 sub-intervals). The move kernel solves photon-segment vs moving-sphere in
  each sub-interval, allowing one hit per step, then continues the rest of the step
  on the new velocity.
- **Contact.** The geometric normal is the photon→centre direction at the hit, with
  no sampling.
  - The sliding slip uses the true surface velocity V_c + Ω_b × (x − c).
  - The twist grip uses the grain-spin knob (0, or along Ω_b at edge c): the ball's
    photon-scale surface spin (levels 1–8), which is not resolved.
  - Same rough-sphere law, D7 PinnedC, stacking.
- **Every photon stays in the DSMC gas.** Photon-photon collisions inside the envelope
  are live and flagged per passage.
- **Statistics.** Hits scale with n_a. Raising n_a while scaling σ down keeps λ (the
  physics) fixed, and a λ-held-fixed comparison checks that.

**Passage tallies (body 0):** entry-angle-to-pole bin (10° steps, folded to 0–90°)
× outcome × species:
- outcomes: 0 clean; 1 photon-photon only; 2 ball hit first; 3 ball hit after a
  photon-photon hit;
- plus the opposite-pole exit count per angle bin and species, and exit helicity.

**Gates:**
- GPU vs CPU continuous hit + contact (replicated keyframes);
- a static ball conserves photon energy and delivered momentum balances;
- a ball with radius → 0 is never hit;
- the swept-centre map of the ball (CPU) shows the donut's polar hole, for comparison
  with Spin mode's disc-and-hole.

### 15.1 Bug found, results rerun, first proton/neutron split (2026-09-29, 4f10674)

**Bug: permeable bodies carved gas volume.** The per-cell precompute still treated
every body as a solid sphere (the Absorber rule). Cells inside a permeable envelope
got near-zero free volume, so their photon-photon candidate count was capped only by
the per-cell limit.
- The in-envelope photon-photon rate came out 2.8× the expected rate at λ = 3, and
  ~40× at λ = 10⁶.
- It was caught because the §15 passage table showed 92% of passages with a
  photon-photon collision, vs ~45% expected.
- Fixed: permeable bodies use the body-free volume. Regression gate
  `permeable_body_does_not_distort_gas_collision_rate`: 0 cells carved, rate 0.657 vs
  0.667 expected.

**§14 shell results rerun (supersede §14.7/§14.8 numbers).** τ_body = 1, grain 0,
PinnedC, stacking; contacted-exit polar/mid/equatorial:

| photon-photon | photon-body | bands | pole-to-pole |
|---|---|---|---|
| twist | twist | 0.084 / 0.333 / 0.583 | 17–19% |
| twist | edge | 0.065 / 0.315 / 0.620 | 7–8% |
| edge | twist | 0.083 / 0.334 / 0.583 | 17–19% |
| edge | edge | 0.064 / 0.315 / 0.621 | 6–10% |

- **The 79–81% "disc" was an artifact of the bug.** So was the attribution to
  photon-photon edge grip. The real shell sprinkler is a modest equatorial lean
  (58–62% vs 50% isotropic), slightly stronger with edge body contacts.
- Pole-to-pole passage is real (7–19% of contacted passages at τ = 1).
- **Proton == neutron still holds in every shell run.**

**§15 instantaneous ball (report_c, all 8 states, λ = 3, n_a = 4000, 1200 steps,
1 seed; free speed; twist grip; grain 1; stacking).** Gas density near the body
is 1.1× n_a, and ~46% of passages have a photon-photon hit, as expected.

| | contacted-exit bands (p/m/e) | helicity of ball-hit exits | torque / hit |
|---|---|---|---|
| proton, all 4 states | 0.105–0.107 / 0.339–0.345 / **0.548–0.556** | **+0.23 to +0.24** | ±0.65–0.67 |
| neutron, all 4 states | 0.109–0.116 / 0.352–0.360 / **0.526–0.532** | **+0.11 to +0.13** | ±0.70–0.71 |

- **This is the first proton/neutron split from mechanics alone,** consistent across
  all four states of each class. There is no imposed profile or redirect, and the
  only input difference is the level-sign pattern.
  - The neutron exits ~2.5 points *less* equatorially (~8σ).
  - The neutron carries about *half* the helicity (0.12 vs 0.23).
  - In words: the neutron sprinkles less disc and less magnetism.
- **The pole-angle table is identical for p and n:**
  - Through-passage is 8.7% for entries within 10° of the pole, 5% at 10–20°,
    1.7% at 20–30°, and ≈0 beyond. That is the built-in polar hole of the swept
    donut.
  - "Photon-photon then ball hit" (the user's knocked-into-the-wall case) is
    1.1–1.3% of passages at every angle.
  - Photon vs antiphoton show no split. The neutron's suppression is **not** yet
    visible in the pole channel; it shows up in *how the ball treats the photons it
    hits*.
- **Why the ball separates p and n when the shells could not:** the ball's real
  instantaneous velocity and spin history differs between sign patterns (mean centre
  speed 1.78c proton vs 1.67c neutron). Time-averaging into shells erased exactly
  that. This vindicates the user's instantaneous-hit decision.
- **PinnedC + ball:** the ball moves at ~1.8c, so a photon held at c cannot get
  away. 88% of hits are push-outs (snowplow), and some photons are overrun. The split
  persists (equatorial 0.57 vs 0.53, helicity 0.09–0.13 vs 0.04–0.07), but this
  combination is inconsistent. **Open decision:** free speed for body contacts
  (photon.html: "newly emitted photons may be going slightly over c"), or reconsider
  the superluminal compounding of Spin-mode level speeds.
- **Caveats:** one seed, one λ, one τ-free geometry, and levels 1–8 as a rigid ball.
  Magnitudes are small (the band split is 2.5 points); the helicity split is large.

### 15.2 BodyFree speed mode: the ball may throw photons off c (2026-09-29)

**User decision:** option 1 from §15.1. Body contacts are free, so a baryon surface
can throw a photon faster (or slower) than c. The sources:
- charge3.html: "The speed of light is the speed at which it is ejected by the
  baryon"; the photons emitted by the electron "are going somewhat faster than c.
  The speed of light may be an average."
- photon.html: newly emitted photons may go slightly over c.

The backup, if the speed question gets out of hand: revisit how Spin mode compounds
level speeds so the ball stays under c.

**Rule (`SpeedMode::BodyFree`, GPU speed_mode 2):**
- **Body contacts:** full rough-sphere mechanics, with no pin.
- **Photon-photon collisions:** still pinned, but each photon returns to its *own
  incoming speed*, not to c (`rough_sphere::pin_pair_to`). Each linear energy is
  unchanged, and the pair's spin energy is restored with one common factor as
  before. Energy stays exact, and with every photon at c this is PinnedC exactly.
- Only a body contact can change a photon's speed. An off-c speed is carried until
  the next body contact or escape.
- g_max is 12 (8 left a handful of overflow candidates per run, out of 47M
  collisions).

**Gates:**
- `rs_gpu_matches_cpu_reference` has a BodyFree + stacking case with speeds of
  0.5–1.5: error 1.0e-6.
- `ball_gpu_matches_cpu` has a BodyFree case: 0 hit/miss disagreements, error
  8.9e-6, 0 photons left inside the ball.

**Results** (`report_c_ball_single_body`, CFM_C_SPEED=bodyfree, twist/twist, grain
1, stacking, λ = 3, n_a = 4000, warmup 400, avg 1200; all 8 states on seed 0xC0C0,
plus seeds 1–3 on the first state of each class):

| | push-outs / run | escape speed | contacted-exit equatorial | helicity of ball-hit exits | torque / hit |
|---|---|---|---|---|---|
| proton (4 states + 3 seeds) | 8–30 | 1.001 ± 0.058 | **0.547–0.557** | **+0.136 to +0.147** | ±0.66–0.68 |
| neutron (4 states + 3 seeds) | 3–20 | 1.001 ± **0.063–0.064** | **0.528–0.535** | **+0.066 to +0.079** | ±0.71–0.73 |

- **The snowplow is gone:** push-outs drop from ~175k per run (PinnedC) to ≤30, and
  no photons are overrun.
- **c emerges as an average:** photons leave at 1.001c with a ~6% spread, never
  imposed. The neutron's spread is consistently wider (0.063–0.064 vs 0.058–0.059,
  in every state and seed). That is a small third p/n tell.
- **The p/n split holds under all three speed rules** (Free, PinnedC, BodyFree) and
  across seeds. The neutron is ~2 points less equatorial and carries ~half the
  ball-hit helicity (0.07 vs 0.14; the absolute helicity is lower than Free because
  photon-photon collisions are pinned).
- **The pole table is unchanged and identical for p and n:**
  - through-passage 9.4% (0–10°), 5.7% (10–20°), 1.7% (20–30°), 0.3% (30–60°);
  - pp→hit 0.8–1.1% at every angle;
  - no photon/antiphoton split.
- **BodyFree is the new default** for the ball report.

### 15.3 Trace-style histograms: new ball vs old Spin-mode trace (2026-09-29)

**New tallies:**
- `TALLY_HIT_LAT`: 180 one-degree bins, body 0, the latitude of each ball-contact
  point about the body centre and pole. This is what Spin mode's exit histogram
  binned: the position of each hit photon relative to the focus centre
  (field_sim.rs).
- `TALLY_EXIT_LAT`: 360 bins, [species][bin], the latitude of each contacted exit on
  the envelope.
- `report_c_ball_single_body` writes per-class CSVs (summed over states) with
  `CFM_C_HIST_DIR`. `CFM_C_SIGNS="a,x,y,z"` runs one custom state; 0 means a torpid
  level.

**Old Spin-mode presets** (godot/config/particle_presets.json):
- Levels 1–8 are all +1 for every particle, so going deeper can use +1 without a
  new assumption.
- The old neutron preset (−a−x−y) ran its z level at **0** (torpid), while the
  proton had z at c. The new neutron states have z at ±c.

**Results** (BodyFree, all 4 states per class, avg 2400; custom torpid-z run avg
4800). Folded |latitude|:

| | eq <30° | mid 30–60° | polar >60° | mean \|lat\| | peaks |
|---|---|---|---|---|---|
| OLD trace proton | 0.714 | 0.285 | 0.002 | 20.1° | 30° |
| **NEW ball proton, contact points** | **0.740** | **0.260** | **0.000** | **19.5°** | **28°** |
| OLD trace neutron (z torpid) | 0.406 | 0.576 | 0.019 | 34.1° | 10, 24, 55° |
| NEW ball, same torpid-z preset | 0.660 | 0.340 | 0.000 | 22.6° | 28° |
| NEW ball neutron (z at c), contact points | 0.628 | 0.372 | 0.000 | 24.0° | 2, 11, 30° |
| NEW ball proton, contacted exits | 0.551 | 0.341 | 0.107 | 30.1° | ~4–10° |
| NEW ball neutron, contacted exits | 0.529 | 0.360 | 0.112 | 31.2° | ~4–17° |
| OLD recycling proton / neutron | 0.584 / 0.308 | 0.345 / 0.482 | 0.071 / 0.210 | 28.1 / 41.5° | 5 / 44° |

- **The new ball reproduces the old proton trace almost exactly:** eq 0.74 vs 0.71,
  mean latitude 19.5° vs 20.1°, peak 28° vs 30°, no polar hits. The new engine's
  kinematics and the old trace agree where they should.
- **The old neutron trace is NOT reproduced**, even with the identical torpid-z
  preset (eq 0.66 vs 0.41). The cause is the hit geometry:
  - The old trace hit photons against a "snake": capsules along the particle's
    recent path, held static over one full turn of the second-outermost orbital
    (`snake_trace_length`). That weights hits by *where the path is*.
  - The instantaneous ball weights hits by *where the ball spends its time*. For the
    proton's path the two agree; for the torpid-z neutron path they do not.
  - The old neutron's mid-latitude butterfly is therefore largely a product of the
    swept-volume method the user chose to retire (§15).
- **New p/n split in the contact geometry itself:** the neutron's ball spends more
  time at mid-latitudes (contact eq 0.63 vs 0.74, mean 24.0° vs 19.5°).
  - Photon-photon scattering on the way out washes most of this out: the
    contacted-exit split is only 0.529 vs 0.551.
  - No polar exit excess for the neutron (0.112 vs 0.107), unlike the old recycling
    profile (0.21). Photon vs antiphoton exits are identical within noise.
- Overlay figure: scratch ball_vs_trace.svg (not committed).

### 15.4 Going deeper: resolving levels 8, 7, 6, 5 (2026-09-29)

**Model.** `ShellBody::depth` (0–4) resolves electron-tier levels 8, 7, 6, 5 as
motion, using Spin mode's own `SpinLevel` rules (level 8 = Z orbit, 7 = Y, 6 = X,
5 = axial precession about Z). The base ball is the outermost *unresolved* level's
sphere.

| depth | ball | radius | centre speed, p mean/max | n mean/max | fastest surface |
|---|---|---|---|---|---|
| 0 | levels 1–8 (spun by 9) | 1/8 | 1.78 / 2.30c | 1.67 / 2.52c | 3.8–4.3c |
| 1 | levels 1–7 (carried by 8) | 1/16 | 2.21 / 3.83c | 1.62 / 3.03c | 3.9–5.4c |
| 2 | levels 1–6 | 1/32 | 2.53 / 4.73c | 1.90 / 3.21c | 4.3–6.2c |
| 4 | levels 1–4 (spun by 5) | 1/64 | 2.72 / 4.86c | 2.19 / 4.01c | 5.5–6.1c |

- **Tests:** `deeper_ball_kinematics` checks depth 0 against the §15 ball exactly,
  checks centre and surface velocity against finite differences at every depth (4e-9),
  and checks that every ball nests inside its parent.
- **Reports:** `report_deeper_ball_map`; `CFM_C_DEPTH`, `CFM_C_DT` and `CFM_C_GMAX`
  in the ball report.
- **Keyframe interpolation error:** ≤2% of the ball radius at depths ≤2, 6% at depth
  4, so depth 4 runs at dt = 0.025.
- **Inner levels use +1 sign** (every Spin-mode preset).
- **The polar axis is never blocked at any depth.**
- **Geometric p/n difference appears with depth:** the proton ball reaches the 40–50°
  latitude band 12–13% of the time, the neutron 5–6% (identical 2% at depth 0).
- **Speed compounds with depth,** faster for the proton. This is the "speed out of
  hand" risk; photons still escape at 1.000c on average at every depth.

**Results** (BodyFree, first state of each class, λ = 3; depth 1/2/4 averaged over
4800/9600/38400 steps; hits are per 2400 steps at dt 0.05, or the same physical time
at depth 4):

| depth | hits/2400 steps p / n | n/p | contacted-exit equatorial p / n | ball-hit helicity p / n | contact eq p / n | contact mean \|lat\| p / n |
|---|---|---|---|---|---|---|
| 0 | 44.1k / 44.2k | 1.00 | 0.547–0.557 / 0.528–0.535 | +0.14 / +0.07 | 0.740 / 0.628 | 19.5° / 24.0° |
| 1 | 13.7k / 11.1k | **0.81** | 0.537 / 0.523 | +0.062 / +0.070 | 0.718 / 0.647 | 19.7° / 22.5° |
| 2 | 3.9k / 3.1k | **0.81** | 0.542 / 0.534 | +0.148 / +0.155 | 0.723 / 0.660 | 18.8° / 21.4° |
| 4 | 1.01k / 0.86k | **0.85** | 0.548 / 0.541 | +0.099 / +0.115 | 0.721 / 0.688 | 19.1° / 20.9° |

- **The depth-0 magnetic (helicity) split does not survive resolution.** From depth 1
  on, p and n helicity agree within noise (±0.006–0.011). The resolved inner levels
  (+1 for both classes, and the fastest: rates 16–64 vs 2–8) dominate the ball's
  surface twist, which carries the helicity. The depth-0 split came from folding the
  level-9 precession into the ball's own spin.
- **The contacted-exit equatorial split shrinks with depth:** 2 points at depth 0,
  1.4 (3σ) at depth 1, then 0.7–0.8 (under 2σ). Photon-photon scattering on the way
  out washes out most of the geometry.
- **The proton's contact profile is depth-invariant:** eq 0.72–0.74, mean latitude
  19–20° at every depth. That matches the old Spin-mode trace, and the user's
  observation that the tiers are fractals of each other.
- **The neutron's contact geometry stays more mid-latitude** (0.65–0.69 vs 0.72),
  converging slowly toward the proton with depth.
- **New robust p/n difference: once the inner levels move, the neutron is hit
  15–19% less often.** At depth 0 the rates are equal. Its slower ball sweeps less
  volume, so a neutron engages (recycles) less of the ambient field than a proton,
  in every depth tested. A candidate mechanical piece of neutron neutrality: less
  intake rather than a different exit profile.
- **Pole table unchanged at every depth:** through-passage 10% / 5.8% / 1.8%. With
  hits 30× rarer at depth 4 and the same through fractions, the "through" channel is
  a property of the photon gas and the envelope geometry, not of the ball.
- **Cost:** hits scale slower than the ball's cross-section (a faster ball sweeps
  more). Depth 4 needs ~40× the run time of depth 0 for similar statistics.

### 15.5 Density sweep: does photon-photon crowding drive the neutron difference? (2026-09-30)

**Setup:** depth 1 (the depth where the intake difference shows), BodyFree, first
state of each class, λ = 3 → 1 → 0.3 (photon-photon mean free path, body radius 1).
- λ = 0.3 needs a finer grid (h = 0.1 instead of 0.25) and n_a = 15000 (13.4M live
  photons; the 2 GiB binding limit caps capacity near 19M). Warmup 2400, avg 4800.
- Collision rates came out at 0.434 / 1.30 / 4.36 per photon per unit time, as
  expected for each λ.

| λ | through-pass (0–10° / 10–20°) | clean passages | hits per passage (hit + pp→hit), p / n | share of hits after a pp collision, p | n/p hit rate | contacted-exit eq, p / n | ball-hit helicity, p / n |
|---|---|---|---|---|---|---|---|
| 3 | 10% / 5.8% | 57% | 0.0089 / 0.0073 | 30% | 0.81 | 0.537 / 0.523 | +0.06 / +0.07 |
| 1 | 3.4% / 2.3% | 21% | 0.0090 / 0.0074 | 64% | 0.82 | 0.540 / 0.529 | +0.05 / +0.05 |
| 0.3 | 0.4% / 0.4% | 2.6% | 0.0086 / 0.0070 | 95% | 0.805 | 0.548 / 0.537 | +0.04 / +0.04 |

- **Density changes which hits come after a photon-photon collision, not how often
  the ball is hit.**
  - At λ = 0.3, 95% of ball hits follow a photon-photon collision inside the
    envelope: the user's "knocked into the wall" channel dominates.
  - But hits per passage are flat (0.0086–0.0090), and hits per photon density are
    flat too.
- **The neutron's lower intake is density-independent** (n/p 0.81, 0.82, 0.805). It
  is geometric (a slower ball sweeps less space), not caused by internal
  photon-photon hits. The internal-hit hypothesis is not supported, as the user
  suspected.
- **The contacted-exit equatorial split is about 1 point at every λ.** At λ = 0.3
  (100k hits) that is ~5σ: small but real, and also density-independent.
- **The pole-to-pole channel closes with density:** 10% → 3.4% → 0.4% for near-pole
  entries, identical for p and n. It is a gas-transparency effect.
- **Density scrambles helicity.** The photon-photon passage helicity falls from
  +0.066 to +0.002, and the ball-hit helicity falls with it; p ≈ n throughout.
- **Speed tail:** g_max-overflow pairs grow with density (proton 685 of 7.0e9
  collisions at λ = 0.3; neutron 3). Negligible bias, but the runaway lives near the
  faster proton ball. Escape speed is unchanged (1.000 ± 0.050 p, ± 0.037 n).

### 15.6 Neutron-model alternatives, all states; charge-pause map (2026-09-30)

**Question (user):** which neutron are we using? The new engine uses Mathis's QCD
sign states with all four baryon levels at c. Old Spin mode ran the neutron with
z = 0 (torpid); the old recycling engine used z = ±0.05c. None was fully
satisfying, so each variant was run through the same test.

**Report additions:**
- `CFM_C_TOP_P` / `CFM_C_TOP_N`: level-12 edge speed per class.
- `CFM_C_INNER`: sign of levels 8–5.
- `CFM_C_INNER_P` / `CFM_C_INNER_N`: per-class "s8,s7,s6,s5".
- `CFM_C_ONLY`: run one class. `CFM_C_SIGNS` accepts ';'-separated states.
- Ball-centre mean speed per state.
- `TALLY_FLUX` (952, len 504) and `FLUX_RADII`: shell crossings by radius ×
  latitude × species × direction; the CSV is `ball_<class>_flux.csv`.

**All at λ = 3, BodyFree, all 4 states per class.** Depth 1 at avg 2400, depth 2 at
avg 4800.

| model | depth | ball speed by state | hits n/p (state-summed) | contacted-exit eq, p / n (state mean) | ball-hit helicity by state |
|---|---|---|---|---|---|
| N1: all levels at c, Mathis signs | 1 | p 2.21/1.82/1.93/2.22, n 1.62/2.21/1.89/2.22 | **0.99** | 0.550 / 0.530 | p +.06/+.15/+.14/+.06, n +.07/+.04/+.06/+.03 |
| N2: neutron z torpid (0) | 1 | n 1.43/1.95/1.65/1.95 | 0.90 | – / 0.515 | n +.14/+.07/+.11/+.06 |
| N3: neutron z 0.05c | 1 | n 1.42/1.95/1.65/1.95 | 0.88 | – / 0.517 | n ≈ N2 |
| N4: BOTH tops at 0.05c | 1 | identical sets | 1.00 | 0.515 / 0.517 | identical |
| N5: inner levels −1 | 1 | p/n speeds permuted vs N1 | 0.99 | 0.547 / 0.530 | permuted |
| N6: user's "z flipped in every tier" neutron (level 8 = −1) | 1 | = N5 neutron | – | – / 0.530 | n +.02/+.07/+.03/+.05 |
| N6 | 2 | p 2.53/1.99/2.17/2.41, n 2.47/1.97/2.47/2.11 | 0.99 | 0.546 / 0.541 | p +.14/+.05/+.14/+.16, **n −.10/−.08/−.09/+.01** |
| control 1: PROTON with the tier-2 z flip | 2 | 2.07/2.45/2.52/2.13 | – | 0.545 / – | **+.03/−.08/−.08/−.07** |
| control 2: neutron, no flip | 2 | 1.90/2.44/2.14/2.46 | – | – / 0.535 | +.16/+.14/+.01/+.14 |

**The §15.4 "neutron hit 15–19% less" is retracted: it was a single-state
artifact.**
- Hits track the ball's mean speed, which depends on each state's outer signs
  *relative to the inner +1 levels*, not on the class.
- Summed over its 4 states, each class spans the same speeds (1.6–2.2c), and
  n/p = 0.99.
- Flipping the inner sign (N5) permutes which states are fast.

**What survives every state and both inner signs: the neutron's contacted exits are
~2 points less equatorial** (0.530 vs 0.547–0.550 at depth 1; 0.5–1 point at
depth 2).

**Torpid or sub-c top (N2/N3):**
- It lowers the disc for whichever particle has it (0.515).
- If both classes have it (N4), p and n are identical, because Mathis's p and n
  states differ only in z relative to a, x, y.
- The old "neutron = no outer spin" difference was therefore a
  spun-top-vs-torpid-top comparison, not a sign-pattern effect.
- magmom.pdf ("the proton must be spinning faster than the neutron") would support
  a slower neutron top, but nothing yet fixes how much slower.

**User's N6 ("z flipped in every tier"):**
- At depth 2 (levels 8 and 7 moving), the neutron's ball-hit photons come out with
  *reversed* helicity against the net-positive ambient field (−0.08 to −0.10 in 3 of
  4 states, errors ±0.012), while the proton's are +0.05 to +0.16.
- Controls:
  - A proton given the same tier-2 z flip also reverses (3 of 4 states).
  - A neutron without it does not.
- So the reversal comes from the inner tier's z-vs-rest arrangement. Under the
  user's definition, where neutron-ness propagates to every tier, it becomes a
  clean p/n magnetic split with the sign neutron.pdf needs ("returns with reversed
  spin").
- Level 4 (tier-1 z) sits inside the rigid ball at every depth we can run, so its
  flip is untested.
- **Caveat:** the output helicity is set by the twist grip against the ball's
  surface spin, whose direction comes from the §14.8 grain-spin rule (grains carry
  the ball's net Ω at edge c). That rule is an open assumption.

**Charge-pause map (λ = 3, depth 1): null.**
- Net radial flux per latitude band is ≤1e-3 of crossings and within 1–2σ at every
  radius 0.5–5.
- There is no polar-in / equatorial-out cell. The only consistent signal is a
  uniform slight inflow near the outer boundary, from how the ambient gas is
  injected there.
- The ball touches <1% of the photons that pass through the envelope, too little to
  drive a circulation.
- A charge-pause needs the recycling (emission) side, or a much stronger
  interaction.

### 15.7 Adopted neutron: z flipped in every tier; confirmation (2026-09-30)

**User decision:** adopt the "z flipped in every tier" neutron. In the ball report
the neutron's levels 8, 7, 6, 5 default to (−1, +1, +1, +1) (`NEUTRON_INNER_SIGNS`)
on top of the Mathis outer states. The proton keeps all +1. The outer-only neutron
is `CFM_C_INNER_N="1,1,1,1"`. Level 4 is not represented (inside the ball).

**Ball-hit helicity by state** (λ = 3, BodyFree, all 4 states per class; ±0.012 at
depth 2, ±0.018 at depth 3):

| run | proton | neutron | class means p / n |
|---|---|---|---|
| depth 2, seed 0xC0C0 (§15.6) | +.14 / +.05 / +.14 / +.16 | −.10 / −.08 / −.09 / +.01 | +0.12 / −0.07 |
| depth 2, seed 1 | +.13 / +.05 / +.14 / +.17 | −.09 / −.08 / −.11 / .00 | +0.12 / −0.07 |
| depth 2, seed 2 | +.16 / +.07 / +.13 / +.15 | −.09 / −.10 / −.11 / +.03 | +0.13 / −0.07 |
| depth 3 (dt 0.025, 16000 steps) | +.17 / +.10 / +.15 / +.17 | +.02 / +.08 / +.05 / +.12 | +0.15 / +0.07 |

- **Depth 2 is reproducible across 3 seeds.** The adopted neutron reverses the
  helicity of the photons it touches in 3 of 4 states (−0.08 to −0.11); the
  +a−x−y+z state stays at ~0 in every seed.
- **At depth 3 the reversal weakens to a halving.** Resolving level 6 (X spin,
  rate 64, +1 for both classes) makes the fastest resolved level common to p and n.
  The neutron's ball-hit helicity is still about half the proton's in every state,
  so the p/n split survives, but not as a sign reversal.
- **The depth trend tracks the §14.8 grain-spin rule.** The surface twist a photon
  meets is the direction of the ball's summed Ω, which the fastest resolved levels
  dominate. The magnitude, and even the sign, of the magnetic split therefore
  depends on how the ball's surface twist is modelled. **Deciding that rule
  mechanically is now the key open question** (see the options in the session
  notes).
- **The contacted-exit equatorial split fades with depth:** ~1 point at depth 2
  (0.542 vs 0.533–0.535, both seeds), ~0 at depth 3 (0.545 vs 0.543).
- Hits, ball speeds and torque per hit: no class-level difference beyond the state
  spread.

### 15.8 The surface-spin rule: rigid and rigid + inner levels (2026-09-30)

**Question:** §15.7 showed the magnetic split depends on the §14.8 grain rule (twist
reference = direction of the ball's summed Ω at edge c). The user asked for option
2 (rigid) to get a fair go, and then option 3 (inner levels) to see if it helps.

**Build:**
- `RoughParams::grain_mode: GrainMode {EdgeC, Rigid, RigidInner}` (GpuParams
  `grain_mode`, formerly `_pad14a`).
- **Rigid:** the twist reference is the ball's actual angular velocity in photon
  spin units, Ω × photon radius, with photon radius = level-1 / level-12 amplitude
  = 1/512 of the body radius. No assumed edge speed.
- **RigidInner:** Rigid plus the unresolved levels 1..(8 − depth), using the
  Spin-mode `SpinLevel` rates and the class signs:
  - rates in photon units: 1, 1, ½, ¼ (levels 1–4), ⅛, ⅛, 1/16, 1/32 (levels 5–8);
  - each level's axis is carried by the unresolved levels above it and the ball
    frame, each at a random phase per contact (hash RNG; their periods are far
    below the keyframe spacing);
  - `ShellBody::{tier1_signs, unresolved_levels, photon_radius}`,
    `BallState::frame`, `baryon_shells::inner_twist`.
- **Keyframes** are now 4 vec4 per keyframe (the frame quaternion is added) plus
  the inner-level table; `BALLKEY_STRIDE` = 45.
- **The adopted neutron flips level 4 as well** (`CFM_C_TIER1_N`, default
  (−1, +1, +1, +1)).
- **Gates:**
  - `ball_gpu_matches_cpu` adds Rigid (error 8.9e-6) and RigidInner (z-flip neutron,
    depth 2, random phases mirrored exactly: error 4.8e-5).
  - The control compares spins too; under Rigid, dropping the ball's spin changes
    photons by only 2.5e-2.
  - `unresolved_levels_rates_and_frame` checks the rates and the frame.
- **Report:** `CFM_C_GRAIN_MODE` = edge | rigid | inner.

**Results** (λ = 3, BodyFree, all 4 states per class; ball-hit helicity, state
means; errors ±0.006 at depths 0–1, ±0.006 at depth 2, ±0.009 at depth 3):

| grain rule | depth | proton | neutron | contacted-exit eq, p / n |
|---|---|---|---|---|
| EdgeC (§15.7) | 2 | +0.12 | −0.07 | 0.542 / 0.534 |
| EdgeC (§15.7) | 3 | +0.15 | +0.07 | 0.545 / 0.543 |
| Rigid | 1 | +0.018 | +0.021 | 0.548 / 0.534 |
| Rigid | 2 | +0.026 | +0.016 | 0.548 / 0.533 |
| RigidInner | 0 | +0.017 | +0.017 | 0.550 / 0.528 |
| RigidInner | 1 | +0.017 | +0.014 | 0.549 / 0.530 |
| RigidInner | 2 | +0.022 | +0.015 | 0.543 / 0.539 |
| RigidInner | 3 | +0.035 | +0.016 | 0.546 / 0.550 |

- **Under both mechanical rules the ball erases handedness for both classes.**
  Ball-hit helicity falls to +0.01–0.04 (from +0.137 on arrival), with no p/n
  difference beyond ~1.5σ at any depth.
  - **Rigid:** the ball's rigid spin is only ~0.03–0.14 in photon units, so the
    twist grip despins photons.
  - **RigidInner:** the inner levels give a twist of order c (levels 1–2 spin at
    exactly edge c in photon units), but their fast, mutually rotating axes make it
    a random direction at each contact.
  - The coherent part (level 4 and level 5, both along the frame's Z) is about 0.1–
    0.4 and flips for the neutron. Projected onto contact normals all over the
    ball, it averages out.
- **The EdgeC split (§15.6–15.7) came from the assumed coherent twist at edge c.**
  No mechanical version of the rule reproduces it.
- **The equatorial exit split survives the rule change at shallow depth:** ~1.4–2.2
  points at depths 0–2, gone at depth 3, as under EdgeC. It is geometric, not a
  twist effect.
- **Reading:** a photon that only bounces off the base ball cannot carry the
  neutron's magnetic signature out. In neutron.pdf the photons "go in, rattle around
  in the neutron, taking the four given spin paths" before leaving. The magnetic
  channel needs photons to travel *through* the spin structure (channelling /
  recycling), which the rigid-ball abstraction does not allow. That points back to
  the emitter / channelling design question.
- The report default stays EdgeC for continuity; Rigid / RigidInner are the
  mechanical references.

### 15.9 The maze as the ball's emission law (2026-09-30)

**Question:** docs/MATHIS_SPIN_PATHS.md showed on the CPU that Mathis's quark.html
maze reproduces his 16-state table as *core emission*. With the fixed Spin-mode
frame the emission is a one-sided lobe. The user chose (1) a **swept** frame, turned
about the pole by the core's level-9 axial phase (the sprinkler), and (2) the
neutron.pdf release: trapped photons funnel to the axis and leave by the
*opposite* pole with the maze's spin.

**Build:**
- `RoughParams::maze: MazeMode {Off, Fixed, Swept}` (GpuParams `maze_mode`,
  formerly `_pad14b`). This mode needs the Ball body model.
- **Every ball contact is a capture.** The photon is re-emitted by
  `maze::emit` (shader `maze_contact`):
  - **Hemisphere:** the photon's helicity in the maze frame picks the start
    patch: negative → north, around +x; positive → south, around −x.
  - **Start d0:** drawn by rejection from the patch, i.e. the starts that
    reproduce all 16 table rows with helical spin, with margin 1e-4.
    Acceptance is about 12% per hemisphere, so 64 tries almost always succeed;
    the fallback is the patch centre (about 4e-4 of captures).
  - **Spin transport:** the photon's spin is carried rigidly from its arrival
    direction to d0.
  - **The maze:** the canonical maze runs with the body's (a, x, y, z) signs:
    90° turns about Z, X, Y, Z, with Set contact spin.
  - **Outcome:** escape = d·d0 ≥ 0, and escapes leave along the maze exit.
    Trapped photons leave along (0, 0, h), the pole opposite the start
    hemisphere.
  - **Speed:** kept relative to the ball surface, so the emission rides the
    moving core. Under PinnedC the speed is c instead.
  - **Stacked levels:** inner stacked spins turn rigidly with the photon.
    |spin| is kept at every level.
- **Maze frame:** `orient`, times a rotation about the pole by θ₉ + ω₉·t
  (Swept) or by 0 (Fixed).
  - `BALLKEY_STRIDE` = 47. The meta vec4's z and w hold θ₉ at the step start
    (mod 2π) and ω₉; [45] = `orient`; [46] = signs.
- **Tallies:** `TALLY_MAZE` (outcome × upright, plus fallbacks),
  `TALLY_MAZE_LAT` (emission latitude), `TALLY_MAZE_AZ` (escape azimuth in the
  body frame). `TALLY_LEN` = 1677.
- **Gates:**
  - `maze::emission_law_matches_canonical_maze`: the exact 90° helpers equal
    `run()`; the patch test agrees with `score()`; the fallbacks lie in the
    patch; every state gives the table outcome; escapes are within 30° of the
    equator; trapped photons leave by the opposite pole.
  - `ball_gpu_matches_cpu` adds three maze cases (swept p, swept n, fixed n
    under PinnedC). Max error is 1.2–1.9e-5 with 0 hit/miss disagreements. The
    control (body z sign flipped) is off by 2–7.
- **Report:** `CFM_C_MAZE` = off | fixed | swept. It writes
  `ball_<class>_maze.csv`.

**Results** (λ = 3, BodyFree, default seed, all 4 states per class, adopted
neutron; contacted-exit bands at the R_D = 6 envelope, after the gas):

| run | hit % | proton p / m / e | neutron p / m / e | hit helicity p / n |
|---|---|---|---|---|
| no maze, Rigid (§15.8), depth 2 | — | — / — / 0.548 | — / — / 0.533 | +0.026 / +0.016 |
| maze **swept**, depth 2 | 0.20–0.26 | 0.053 / 0.276 / **0.671** | **0.214** / 0.488 / 0.298 | +0.092 / −0.001 |
| maze fixed, depth 2 | 0.20–0.26 | 0.063 / 0.296 / 0.642 | 0.211 / 0.491 / 0.299 | +0.078 / +0.008 |
| maze **swept**, depth 0 | 2.9–3.0 | 0.045 / 0.239 / **0.717** | **0.251** / 0.571 / 0.179 | +0.095 / +0.002 |

- **At the ball:**
  - Every proton state emits 100% within 30° of the equator. Every neutron
    state emits 100% from the poles.
  - **Swept vs fixed azimuth:** the swept frame fills the ring evenly (escape
    octants 0.09–0.16). The fixed frame gives **two opposite lobes**, not one:
    both helicities arrive, and each picks its own hemisphere and side. Which
    quadrants they fill depends on the state.
  - By the r = 6 envelope the latitude bands barely differ between swept and
    fixed, because the ball's orbital motion and the gas already smear
    azimuth.
- **The proton/neutron electrical split is now large:**
  - Contacted proton exits are 0.67–0.72 equatorial; neutron exits are
    0.18–0.30 equatorial and 0.21–0.25 polar.
  - Before, both classes were ~0.54 equatorial.
  - What the construction fixes: proton = disc, neutron = poles, from
    Mathis's table plus neutron.pdf's release rule, with nothing fitted.
  - What the run adds: the split survives transport through the gas. The
    neutron's polar jet widens a lot (100% → 21–25% polar at r = 6); the
    proton disc widens less.
- **The helicity split is back, mechanically.**
  - Photons that hit carry +0.09 out for protons and about 0 for neutrons.
  - Neutron states pair by the z sign: z = +1 gives +0.02 to +0.04, and z = −1
    gives −0.02 to −0.04. The trapped release goes along the pole chosen by
    the arrival helicity, and the last Set contact imprints the z sign along
    that pole.
- **Charge-pause flux map** (net (out − in)/(out + in) × 10³ by radius and
  band; the noise at r = 1 is ~1.6 at the poles and ~0.6 at the equator):
  - **Depth 2:** null, as before. The ball, radius 1/32, captures 0.25% of
    passages. What remains is the uniform +1 to +1.7 drift toward the
    boundary seen in every run.
  - **Depth 0** (ball radius 1/8, 3% of passages):

    | class | band | r = 1 | r = 2 | r = 4 |
    |---|---|---|---|---|
    | proton | poles | net intake −7.5 / −8.4 (S / N) | −4.6 / −1.7 | ≈ baseline |
    | proton | mid | −5.2 / −2.8 | | |
    | proton | equator | net outflow +5.4 | +2.5 | ≈ baseline |
    | neutron | poles | net outflow +11.8 / +25.0 (S / N) | | north pole still +4.3 |
    | neutron | mid | +2.8 / +18.3 | | |
    | neutron | equator | net intake −12.5 | | |

    - **The proton shows Mathis's recycling pattern:** intake at the poles,
      emission at the equator. The intake side was not imposed. It is where
      the capture profile exceeds the emission profile.
    - **The neutron is reversed:** intake at the equator, emission at the
      poles.
    - The neutron's north/south asymmetry comes from the ambient gas's net
      arrival helicity (+0.137), which picks the release pole. It is a
      property of the gas, not of the neutron.
  - **No clean in/out reversal (charge-pause) at a finite radius:** the
    signals decay into the boundary drift by r ≈ 4. The emitter handles only
    3% of the gas. A real pause probably needs the full recycling rate
    (Mathis: ~19× the mass per second) or a second body feeding the first.
- **Open questions:**
  - Neutron intake: in Mathis the neutron's through-charge enters at a pole.
    Here capture happens wherever the ball is hit (mostly equatorial). That
    makes the neutron's equator a net sink, which may be wrong.
  - Emission strength (the intake cross-section) is set by the ball radius,
    i.e. by the depth.
  - Upright fractions for protons are 0.51–0.77 by state, because arriving
    spins aren't helical. That is secondary.

### 15.10 Two maze bodies side by side (2026-09-30)

**Question:** do two §15.9 maze bodies feed each other, and does a charge-pause
form between them?

**Build:**
- **Emitter tag:** photon flag bits 17–19 hold 1 + the body whose maze last
  emitted the photon (0 = never captured).
- **`TALLY_FEED`** [capturing body × tag] counts every capture by who emitted
  the photon last.
- **`TALLY_LINE`** counts crossings of planes perpendicular to the body-0 →
  body-1 axis, every 0.25 from u = −2, inside radius 0.5 of the axis. It
  splits them by tag class (never captured / body 0 / body 1) and direction.
  `TALLY_LEN` = 1943.
- **Gate:** `two_body_feed_bookkeeping`. The feed sums equal the contacts per
  body, both bodies capture, and traffic crosses the mid-plane both ways.
- **Report:** `report_two_bodies` runs the isolated baselines, then pairs
  pp / pn / nn, side by side (separation along x, in each other's equatorial
  plane) or axial (along the pole). Env: `CFM_2_PAIRS`, `CFM_2_GEOMS`,
  `CFM_2_SEP`, plus the usual `CFM_C_*`.
- **Setup:** swept maze, BodyFree, depth 0, λ = 3, first sign state per class,
  adopted neutron.

**Results** (share of each body's captures that its neighbour emitted last;
separation 2.5 / 2.05, body envelopes of radius 1):

| pair | side by side | axial |
|---|---|---|
| p – p | 0.002 & 0.002 / 0.002 & 0.002 | 0.001 & 0.000 / 0.000 & 0.000 |
| p – n (p, n) | 0.000, 0.002 / 0.000, 0.003 | **0.004**, 0.000 / **0.005**, 0.000 |
| n – n (lower/left, upper/right) | 0.000 & 0.000 / 0.001 & 0.000 | **0.004** & 0.001 / **0.006** & 0.002 |

- **The feeding sorts by geometry the way Mathis's nucleus needs:**
  - A proton's equatorial ring feeds a side neighbour (p–p side; the neutron
    in p–n side) and never an axial one.
  - A neutron's polar jets feed an axial neighbour and never a side one. In
    p–n axial, the neutron's jet pours into the proton's pole, which is the
    proton's net-intake region (§15.9).
  - In p–n side, net flow along the line runs from the proton into the
    neutron's equator (the neutron's net intake region), +16 to +29 × 10⁻³.
  - Nothing here is fitted; it follows from the §15.9 emission law.
- **But the coupling is about 100× too weak to matter:**
  - The neighbour supplies ≤ 0.6% of captures.
  - Capture rates stay at 0.98–1.015 × isolated.
  - Gas density along the line stays at 0.95–0.99 n_a, with no pile-up in the
    gap.
  - The tag-decomposed line flux shows each body's own emission pattern
    unchanged by its neighbour: the streams pass through each other at λ = 3.
  - There is no charge-pause: the net flow between the bodies is just the sum
    of the two emission patterns.
- **Why:** each ball captures ~3% of the photons crossing its envelope. Only
  ~4–5% of the gas near a body has ever been re-emitted (the "share tagged"
  column). In Mathis's picture the near field of a nucleon is mostly its own
  recycled charge, so the intake has to capture most of what passes through,
  not ~3%.
- **Unexplained:** in n–n axial the lower body is fed ~3× more than the upper
  one (about 90 vs 30 captures), even though the release-pole bias
  (+0.137 arrival helicity → north) should favour the upper body. The counts
  are small.
- **Next lever:** the intake cross-section / emitter strength (open since
  §15.9). Until a body recycles most of the charge crossing it, neighbours
  cannot feed each other enough for a charge-pause or binding.

### 15.11 Intake scaffolding and the first emergent recycling loop (2026-09-30)

**User direction:** the end goal is MATHIS_SPIN_PATHS §D option 2, intake that
*emerges* from the field. Mathis: the equatorial emission drives incoming charge
to the poles, with feedback up to a stable maximum. Options 1 (a capture rule) and
3 (a holding tank) are scaffolding. They are allowed as steps because simulating
10¹¹ real photons is not. First test: can a body emit hard enough to start the
loop?

**Build:**
- `RoughParams::intake: Intake {Ball, Envelope{p}, Polar{aperture}}`.
  - A photon entering a maze body's envelope (radius 1) is taken in with
    probability p anywhere (Envelope), or when it enters within `aperture` of
    the axis (Polar).
  - It is funnelled to the core and leaves through the maze. Ball contacts
    still capture as in §15.9.
- **Holding tank:** `hold_time`, `hold_time_neutron`, `hold_cap`.
  - Captured photons are flagged held (flag bit 20; c[1] = release step) and
    ride the core, taking no collisions (collide skips pairs with a held
    photon).
  - At the release step they leave through the maze.
  - The engine tracks the count per body (`DsmcEngine::held`) and closes the
    intake while it is at the cap. The cap is soft: it lags one step.
- `MazeMode::Isotropic`: control that re-emits in a random direction, spin
  carried rigidly.
- Keyframe [47] per body = (intake open, hold steps, intake parameter,
  intake mode); `BALLKEY_STRIDE` = 48.
- Tallies:
  - `TALLY_HOLD` [b × in/out];
  - `TALLY_CAPT_LAT` (body-0 intake latitude, by never-captured / recaptured);
  - `TALLY_ENV_CAPT`;
  - `TALLY_LEN` = 2315.
- **Gate `intake_tank_bookkeeping`:**
  - p = 1 leaves no clean passages;
  - tank in − out = host count = photons flagged held;
  - a cap turns photons away;
  - the isotropic control emits 0.502 within 30° of the equator (0.5 expected);
  - the maze emits 1.000 there.
  - Default behaviour is unchanged: all earlier gates are bit-identical.
- **Reports:** `report_intake` (`CFM_I_RUNS` = "intake:emission:hold;...",
  `CFM_I_CLASS`) and `report_two_bodies` + `CFM_2_INTAKE`.

**Results** (depth 0, BodyFree, n_a = 4000, first sign state):
- **Emitter strength:** with envelope p = 1 a proton recycles 609 photons per
  step at λ = 3. Ball-only recycles 18.3 and polar aperture 1/3 recycles 54.
- **The option-2 test.** With intake equally likely everywhere on the
  envelope, where does the *never-captured* intake arrive? No field gives
  |lat| 0–30 / 30–60 / 60–90 = 0.500 / 0.366 / 0.134. Ratios to that
  expectation:

  | λ | proton maze polar / equatorial | isotropic control | maze ÷ control, polar | recaptured share |
  |---|---|---|---|---|
  | 3 | 1.100 / 0.949 | 1.043 / 0.980 | **1.05** | 3% |
  | 1 | 1.213 / 0.891 | 1.057 / 0.973 | **1.15** | 9% |
  | 0.3 | 1.456 / 0.783 | 1.092 / 0.955 | **1.33** | 27% |
  | 0.3, neutron | 0.705 / 1.161 | 1.072 / 0.972 | **0.66** | 22% |

  - **The proton's disc pushes its own intake toward the poles**, and the push
    grows with gas density: it is collisional, as in Mathis's "drives off
    ambient photons that are incoming, by direct bombardment" (season.pdf).
    Nothing in the rule prefers the poles.
  - **The neutron's polar jets do the reverse:** its intake moves to the
    equator. The mechanism is general (intake moves away from wherever a body
    emits). With our neutron release rule, that contradicts Mathis's
    pole-to-pole neutron, which takes in at a pole. This is a tension to
    resolve, not a confirmation.
  - The ~4–9% polar excess in the isotropic control is an unexplained
    baseline, common to both runs, so compare maze against control rather
    than against 0.134.
  - Emission shields intake: captures fall with density (609 → 458 per step
    from λ = 3 to 0.3). The isotropic control falls the same way, so this is
    not maze-specific.
- **Two bodies at λ = 1, envelope p = 1, separation 2.5.** Share of captures
  fed by the neighbour:

  | pair | side by side | axial |
  |---|---|---|
  | p – p | 0.096 / 0.098 | 0.042 / 0.050 |
  | p – n (p, n) | 0.051, 0.097 | **0.116**, 0.050 |
  | n – n | 0.050 / 0.050 | **0.111 / 0.169** |

  - This is up 20–30× from §15.10 (≤ 0.006).
  - The geometry sorting survives: the disc feeds a side neighbour, and the
    jets feed an axial one.
  - In p–n axial the neutron's jet crosses the gap into the proton with net
    flow −0.4 to −0.6 (neutron-tagged), a one-way axial handoff. In
    symmetric pairs the two emission streams meet head-on in the gap (e.g.
    p–p side at the midpoint: +0.35 / −0.33, net ≈ 0).
  - Capture totals stay 0.93–1.05 × isolated: fed charge replaces fresh
    charge rather than adding to it.
- **Status of the loop:**
  - Emission now shapes intake, which is the first half of Mathis's loop,
    and emerges.
  - The intake *amount* is still set by the scaffold (p = 1 at the envelope).
- **Next steps toward option 2:**
  - Lower p (or tie capture to the local incoming flux) and see whether the
    focusing still steers what gets in.
  - Test whether a self-limiting maximum appears (Mathis's "stabilizes").
  - Resolve the neutron intake tension.
  - The tank is built but untested for physics.

#### 15.11b Lower p, and does the loop close? (2026-09-30)

`TALLY_CAPT_LAT` now counts envelope captures only (ball captures sit at the ball
radius; they stay in `TALLY_HIT_LAT`).

**Lower p (proton, λ = 0.3, maze vs isotropic control, same p):**

| p | captures/step | fresh polar intake ratio | equatorial ratio |
|---|---|---|---|
| 1 | 458 | 1.33 | 0.82 |
| 0.3 | 171 | 1.09 | 0.94 |
| 0.1 | 74 | 1.045 | 0.98 |

- The field still steers intake at every p.
- The steering is a **linear response** to emission strength: about 0.06% more
  polar intake per captured-and-re-emitted photon per step. There is no
  threshold and no runaway.
- With uniform capture probability, steering changes *where* charge arrives
  but not *how much* is taken in, so it cannot feed back.

**Loop closure with polar-only intake.** Intake only near the poles, so
poleward steering should raise intake, emission, and then steering:

| aperture | λ | envelope captures/step, maze vs isotropic | change |
|---|---|---|---|
| 1/3 | 0.3 | 34.5 vs 33.9 | +1.8% |
| 0.6 | 0.3 | 114.0 vs 108.9 | +4.7% |
| 1/3 | 1 | 36.0 vs 35.4 | +1.7% |
| 0.6 | 1 | 125.0 vs 121.3 | +3.1% |

- **The loop closes:** the disc raises its own polar intake. Statistical noise
  is ~0.3%.
- **Its gain is small:** roughly 0.04 extra intake per extra emitted photon,
  far below the ~1 needed for Mathis's "accelerates … up to some calculable
  maximum".
- The gain rises with aperture and with density. Raising it means more
  emitted-vs-incoming collisions just outside the envelope: a denser near
  field, stronger emission per body, or a longer interaction zone.

#### 15.11c The holding tank does not raise emission per body (2026-09-30)

**Fix:** held photons all sat in the core cell (~30k at a hold of one level-12
cycle). The collide kernel drew O(count²) candidate pairs there and rejected
every one, so the step ran ~10× slower and the cell overflowed MAX_CELL.
- Held photons now go to a **parking bucket** (index `num_cells`). Dead
  photons go to `num_cells + 1`.
- Compaction keeps the parking bucket, and collide never visits it.
- The sorter has `num_cells + 2` buckets.
- Suite: 210 passed / 0 failed.

**Test** (proton, λ = 0.3, hold = π, i.e. one level-12 spin cycle, and
hold = 10):

| run | captures/step | releases/step | held | fresh polar ratio (no field = 1) |
|---|---|---|---|---|
| env p = 1, no tank (§15.11) | 458 | — | 0 | 1.456 |
| env p = 1, hold π | 448 | 444 | 28k | 1.492 |
| env p = 1, hold 10 | 439 | 556* | 90k | 1.500 |

\* Still draining warm-up captures. The window starts at step 300, and a hold
of 10 is 200 steps.

**Polar-only intake (aperture 0.6), maze vs isotropic envelope captures:**
- no tank: +4.7%;
- hold π: +5.2% (114.5 vs 108.8);
- hold 10: +5.6% (114.2 vs 108.1).

**Reading:**
- **In steady state a tank re-emits exactly what it takes in**, so it cannot
  raise emission per body. Measured: releases = captures (444 vs 448).
- It removes rate × τ photons from the gas (28k–90k here).
- It nudges the steering up by ~2–3% (polar 1.456 → 1.49) and the loop gain
  by under a point. That is consistent with fewer gas photons near the core,
  not with stronger emission.
- **Emission per body is capped by what arrives.** Raising it needs more
  arriving charge: a denser ambient, or a neighbour's emission. Holding it
  longer doesn't help.
- The tank's real use is the capacity / held-charge targets (EMC saturation,
  15 m_e held). It is not a loop amplifier.

### 15.12 Short stacks: does lining up nucleons raise the loop gain? (2026-09-30)

**Setup:**
- `report_stack`: 4 maze bodies in a row, separation 2.2 (envelopes 0.2
  apart).
- Axial (along the poles) or side (equatorial plane), λ = 0.3, polar-only
  intake (aperture 0.6), depth 0, no tank.
- Loop gain per body = envelope captures with the maze disc vs the
  isotropic-emission control (single proton: +4.7%, §15.11b).

| stack | bodies (in row order) | gain per body |
|---|---|---|
| p-n-p-n axial | p (end), n, **p (between two n)**, n (end) | +4.5%, −11.6%, **+15.2%**, −9.3% |
| p-p-p-p axial | | +0.4%, −3.0%, −3.3%, +1.2% |
| p-n-p-n side | | +5.8%, −7.1%, +6.1%, −7.5% |
| p-p-p-p side | | +4.5%, +3.6%, +3.3%, +4.7% |

- **Alternating p-n axially is the one arrangement that amplifies the
  loop.** The proton between two neutrons triples its single-body gain
  (+15%), and 20% of its intake comes from neighbours. The neutron jets
  pour into its polar intake: Mathis's nuclear axis with neutrons feeding
  protons.
- **Protons pole-to-pole shade each other** (−3%). Side-by-side rows behave
  like isolated bodies.
- **Neutrons lose intake (−7% to −12%) under polar-only intake**, because
  their own polar jets block their polar intake. This is the same tension as
  §15.11: our neutron releases charge where Mathis's neutron takes it in.
- Even the best case stays far below a self-sustaining gain (~1).

### 15.13 Denser local field: the recycling loop starts to self-confine (2026-09-30)

**User's lead:** the local charge field is probably far denser than we have
run.

**Mathis on density:**
- An average charge-field density of 1.54e-29 kg/m³, about 5.6e7 photons/m³
  (photon3.pdf). This is a universal average.
- Heat = photon density (heat.html), with no room-temperature figure.
- At proton scale the field is "quite full" (fine3.pdf).
- Converting to a proton-scale mean free path hinges on the photon's
  effective size, which his figures leave open by ~17 orders of magnitude:
  the 1e-24 m radius vs the c²-scaled field size. So λ stays a free
  parameter.
- The usable target is that a proton's near field is dominated by its own
  emission. The measured proxy is the **recaptured share** r of intake: each
  photon recycles 1/(1 − r) times on average before escaping.

**Run:** single proton, envelope intake p = 1, maze disc vs isotropic control.
Finer cells (h = 0.1) and n_a = 8000 (`CFM_C_H` added to `report_intake`).

| λ | captures/step, disc / control | recaptured share, disc / control | recycles per photon, disc | fresh polar intake, disc ÷ control |
|---|---|---|---|---|
| 0.3 | 951 / 877 | 0.298 / 0.266 | 1.42 | 1.28 |
| 0.15 | **957 / 776** | **0.533 / 0.440** | **2.14** | 1.34 |

- **Retracted in §15.14:** the disc-beats-control ordering below was an
  artifact of dt = 0.05 ≥ λ/2. With dt ≤ λ/5 the isotropic control
  recaptures *more* than the disc at every λ.
- **The disc now holds its charge better than isotropic emission.**
  - At λ = 0.15 the disc body recycles each photon 2.1 times on average,
    against 1.8 for the control.
  - It takes in 23% more in total, because its core ball catches back about
    200 of its own emitted photons per step (21 for the control).
  - The concentrated disc scatters more of its outflow back onto the core.
  - This is the first sign of the self-confinement Mathis describes: trapped
    photons held in by the boundary (fine3.pdf).
- The recaptured share rose 0.03 → 0.09 → 0.27/0.30 → 0.53 as λ went 3 → 1
  → 0.3 → 0.15. A near field dominated by emission (r → 1) looks reachable at
  higher density.
- Polar steering holds at about 1.3× the control. The h = 0.1 run gave 1.28
  vs 1.33 at h = 0.25, so it is resolution-stable.
- **λ = 0.1 did not finish.** At h = 0.1 the cells at the core overflow
  MAX_CELL already at λ = 0.15 (warned once), and at 0.1 the collide pass
  stalled for over an hour. It was stopped.
- **Going denser needs a better grid first:** finer cells near the body, or
  a cap on per-cell candidate counts.

#### 15.13a Dense cells: parallel NTC rounds (2026-10-01)

**Why λ = 0.1 stalled:** the collide kernel ran each cell's NTC candidate loop
on thread 0. The cap is n² candidates, up to ~4M for a 2048-photon cell. The
crowded cells around a strong emitter serialized every step.

**Fix** (`dsmc_collide.wgsl`):
- The pair body is now `try_pair(i, j, ...)`.
- Cells with m ≤ `PAR_MIN_CANDIDATES` (8192) keep the original serial loop.
  These are bit-identical: the suite is unchanged at 210 passed.
- Denser cells run **parallel rounds:**
  - each round pairs sorted position i with i ^ mask, a random perfect
    matching of the power-of-two padded list;
  - every unordered pair is equally likely across rounds;
  - each valid pair is a candidate with probability
    sel = m (len − 1) / (rounds · n(n−1)/2);
  - rounds = ⌈m (len − 1) / (n(n−1)/2)⌉;
  - pairs within a round are disjoint (storageBarrier + workgroupBarrier
    between rounds).
- `TALLY_PAR_CELLS` counts such cell-steps.
- **Gate `dense_cells_parallel_collision_rate`:** 1200 photons per unit cell,
  ~14k candidates per cell-step. All 1280 cell-steps take the parallel path.
  The collision rate is 797.98 vs analytic n σ ⟨g⟩ = 800.00 (0.25%).
- **Limit:** a cell still pairs only its first MAX_CELL = 2048 photons. The
  workgroup memory limit is 16 KiB; overflow is still tallied.

#### 15.13b λ = 0.1 with parallel rounds (2026-10-01)

**Superseded by §15.14:** these runs used dt = 0.05 (half a free path per
step) and R_D = 6, and hid g_max overflow warnings; the converged numbers
are lower and the disc/control ordering reverses.

Single proton, envelope p = 1, h = 0.1, n_a = 8000; disc vs isotropic control:

| λ | recaptured share, disc / control | recycles per photon, disc / control | captures/step, disc / control | fresh polar steering |
|---|---|---|---|---|
| 0.3 | 0.298 / 0.266 | 1.42 / 1.36 | 951 / 877 | 1.28 |
| 0.15 | 0.533 / 0.440 | 2.14 / 1.79 | 957 / 776 | 1.34 |
| 0.1 | **0.627 / 0.546** | **2.68 / 2.20** | **938 / 747** | **1.39** |

- **Every measure of the loop keeps strengthening with density:**
  - photons recycle more often;
  - the disc out-recycles isotropic emission by more;
  - the disc's self-recapture lifts total intake 26% over the control;
  - polar steering rises.
- **Over the whole sweep** (λ = 3 → 0.1), the disc's escaping share 1 − r
  fell from 0.97 to 0.37. Between λ = 0.3 and 0.1 it scales roughly as
  λ^0.58.
- **Extrapolation** (not measured): r ≈ 0.9, i.e. 10 recycles per photon, a
  near field dominated by the body's own charge, would need λ ≈ 0.01. That
  is 10× denser than now, with cells ≤ λ: beyond a uniform grid over
  R_D = 6 on this GPU.
- **Next engineering step:** a nested or near-body-refined grid (or a smaller
  domain with a matched outer boundary) to reach λ ~ 0.01–0.03 near the body.

### 15.14 Converged dense field: recapture rises, the disc circulates rather than confines (2026-10-01)

**Goal (user):** a much denser near-body field. First the λ = 0.1 result was
checked for convergence; it was not converged, and fixing that changed the
picture.

**Numerics found and fixed:**
- **Time step.** dt must be ≤ λ/5. At λ = 0.1 (R_D = 3) the recaptured share
  was 0.567 / 0.488 / 0.483 at dt = 0.05 / 0.02 / 0.01. A step of half a
  free path inflated recapture.
- **Cell size.** h ≈ λ is enough: 0.527 / 0.500 / 0.496 at h = 0.2 / 0.1 /
  0.05 (λ = 0.1, n_a raised to keep ≥ 4 photons per cell).
- **Drift.** None: the recaptured share is flat from the first few free-path
  times on (block traces, `CFM_C_BLOCK`).
- **Domain radius.** The escape boundary at R_D lets photons out that an
  unbounded dense field would return. Diffusion theory gives escape
  E(R_D) = E_∞ · R_D / (R_D − a). Fitted on R_D = 2 and 3 at λ = 0.1, it
  predicted 0.549 at R_D = 4.5; measured 0.548. All infinite-field numbers
  below come from that two-radius fit; a rises toward the envelope radius 1
  as λ falls (0.74 → 0.92), as theory says it should.
- **Fermi heating.** With the §15.9 law the maze keeps the photon's speed
  relative to the ball surface and adds the surface velocity. The ball moves
  at ~2c, so each recapture random-walks the speed upward. In a dense field
  photons recycle many times: tails reach 13–18c, 1–3% are above 4c, and the
  NTC bound g_max overflows thousands of times per run, biasing collision
  rates. Earlier report filters had hidden these warnings.
  - New `RoughParams::maze_speed: MazeSpeed {Relative, EjectC}`. `EjectC`
    ejects at c relative to the ball surface (charge3.html: "The speed of
    light is the speed at which it is ejected by the baryon"). The lab speed
    is then bounded by |V_surface| + c ≈ 3.8.
  - Encoded as bit 8 of `GpuParams::maze_mode`. The default stays `Relative`,
    so all earlier gates are bit-identical. `report_intake` now defaults to
    `EjectC` (`CFM_I_SPEED` = ejectc | rel).
  - **Gate `maze_eject_c_bounds_speed`:** λ = 0.1, 1500 steps. EjectC max
    speed 3.81; Relative 10.7.
- **Report knobs:** `CFM_C_DT`, `CFM_C_RD`, `CFM_C_BLOCK`, `CFM_I_SPEED`,
  plus a speed census and the circulation line (net crossings per capture,
  polar in / equatorial out).

**Sweep** (single proton, envelope p = 1, EjectC, dt = λ/5; h = 0.1 with
n_a = 8000 at λ = 0.1, else h = 0.05 with n_a = 32000). Recaptured share:

| λ | disc, R_D 2 / 3 | disc, unbounded field | recycles per photon | control, R_D 2 / 3 | control, unbounded |
|---|---|---|---|---|---|
| 0.1 | 0.403 / 0.500 | 0.62 | 2.7 | 0.482 / 0.564 | 0.67 |
| 0.05 | 0.545 / 0.636 | 0.74 | 3.8 | 0.646 / 0.714 | 0.79 |
| 0.03 | 0.641 / 0.720 | 0.81 | 5.1 | 0.755 / – | – |
| 0.02 | 0.710 / 0.774 | **0.84** | **6.4** | 0.825 / – | – |

| λ | fresh polar steering (disc; control ≈ 1.02–1.06) | net flow at r = 1.5 per capture, polar in / equatorial out (control) |
|---|---|---|
| 0.1 | 1.37 | 0.057 / 0.115 (0.001 / 0.022) |
| 0.05 | 1.48–1.52 | 0.050–0.056 / 0.097–0.114 (0.003 / 0.019) |
| 0.03 | 1.59–1.64 | 0.047–0.049 / 0.079–0.106 (0.005 / 0.012) |
| 0.02 | **1.68–1.70** | 0.041–0.043 / 0.079–0.086 (0.002 / 0.015) |

**Results:**
- **Recapture keeps rising with density.** The unbounded-field escape share
  is E_∞ ≈ 1.3 λ^0.54. A near field that is 90% the body's own charge
  (r = 0.9, 10 recycles per photon) extrapolates to λ ≈ 0.008.
- **The disc does not confine its charge better than isotropic emission. It
  confines it worse,** by 0.05–0.11 in r at every λ. §15.13's ordering was the
  coarse-dt artifact.
- **What the disc does instead is circulate.** It drives a net flow inward
  at the poles and outward at the equator, about 5% and 8–11% of its intake
  at r = 1.5. The isotropic control has essentially none. That equatorial
  outflow carries the disc's own photons away, which is why it recaptures
  less. This is the shape of Mathis's charge-field loop (in at the poles,
  out at the equator), it emerges, and it holds per capture as density
  rises.
- **Steering strengthens with density** without saturating: fresh intake
  arrives 1.37 → 1.70× the no-field polar share as λ goes 0.1 → 0.02. The
  control stays at 1.02–1.06.
- **Intake is set by the ambient field.** Captures per unit ambient density
  per unit time stay flat (≈ 20k → 17.5k per n_a = 8000 from λ 0.1 to 0.02).
  A net-zero recycler cannot raise its own intake. In the diffusive limit
  its near field is not denser than ambient, only more of it is its own
  charge. No runaway, and no self-limiting maximum yet; a maximum would need
  intake that is not net-zero (hold, or emission ≠ capture).
- **Relative vs EjectC** (λ = 0.03, R_D = 2): Relative recaptures more (0.753
  vs 0.641) but steers less (1.35 vs 1.59) and circulates a third as much
  (0.014 / 0.028). It also runs with 6269 g_max overflow warnings, so its
  numbers are biased.
- **Cost.** λ = 0.02 at R_D = 3 is 2.6M photons, 18k steps, 30 min. λ ≈
  0.008 at h = λ would need ~16× the photons per unit volume: past this GPU
  without variable photon weights near the body.

### 15.15 The neutron at density: an emergent south-to-north through-channel (2026-10-01)

**Setup:** as §15.14 (EjectC, envelope p = 1, dt = λ/5, h = 0.05,
n_a = 32000, R_D = 2). `report_intake` now also prints a north / south
split: body emission share above +60° / below −60° latitude, fresh intake
share there (no field: 0.067 each), and net inflow per capture at r = 1.5.
`CFM_I_PHI` sets the ambient photon fraction (default 2/3, Earth-like).

**Lumped poles (as in §15.11):**
- The neutron recaptures far less than the proton or its control: 0.35 /
  0.37 at λ = 0.05 / 0.03, against the proton's 0.55 / 0.64 and the control's
  0.65 / 0.75. Its recapture barely rises with density.
- Fresh polar intake is 0.89–0.94× the no-field share, with a net *outflow*
  over the poles together. This is the §15.11 "tension".

**Split by pole, the tension goes away.** The neutron is a one-way channel:

| ambient photon fraction | emission N / S | fresh intake N / S | net inflow per capture N / S |
|---|---|---|---|
| 0.5 (balanced) | 0.509 / 0.491 | 0.048 / 0.068 | −0.008 / +0.001 |
| 2/3 | **0.797 / 0.203** | 0.042 / 0.073 | **−0.059 / +0.037** |
| 1.0 | 0.898 / 0.102 | 0.040 / 0.077 | −0.081 / +0.051 |

- **In at the south pole, out at the north,** with a strength that rises with
  the field's photon excess and vanishes in a balanced field. That is
  neutron.pdf: photons enter the south pole, rattle through, and exit the
  opposite pole; antiphotons do the reverse; in a balanced field the neutron
  looks neutral.
  - Nothing here was fitted. The exit pole comes from the maze's trapped-photon
    rule (exit along the helicity pole, §15.9) acting on the species mix.
  - Lumping both poles together averaged an inflow pole with an outflow pole.
- **The proton also has a N/S asymmetry,** but it does not depend on field
  balance: fresh intake 0.082 / 0.110 (φ = 2/3) vs 0.083 / 0.111 (φ = 0.5);
  net inflow +0.007 / +0.042. So it comes from the body's own kinematics
  (the swept frame and level-9..12 motion), not from the field. The neutron
  shows the same intake skew at φ = 0.5 with no net flow. Unexplained; worth
  a look before reading south-dominance into it.
- **Caveat:** the neutron's polar jets crowd the core cells. There were
  1900–5000 MAX_CELL overflow warnings per run (that cell's collisions use
  only its first 2048 photons). The proton runs had none.

**Mathis on capacity** (for the next step, nucleus assembly):
- deut.pdf: the neutron's channel strength is at most 0.685 of the proton's
  (magnetic moment). Tritium's two neutrons give 1.37 through one proton, more
  than it can channel, so one is "kicked out of the channel eventually".
- water2.pdf: too much axial charge "blows the stacked alphas apart".
- uf4.pdf: an alpha's hole limits the charge through it to two protons' worth.
- drude.pdf: "Alphas have a maximum amount of charge they can recycle".
- The stability rule is therefore a capacity limit: overload pushes the
  extra nucleon out.

### 15.16 First forces between a proton and a neutron (2026-10-01)

**User direction:** don't force a maximum recycling rate. Intake is set by
the ambient, and Mathis's nuclei hold or fail by each baryon's channel
*capacity* (overload pushes the extra nucleon out, §15.15). So the next goal
is a nucleus that holds on its own forces.

**Report `report_pair_force`:** two maze bodies, envelope p = 1, EjectC.
- The force on a body is the momentum its contacts and captures deliver
  per unit time: absorption plus emission recoil (pause.html: charge
  momentum is radially out from its emitter).
- `CFM_F_RD` fixes the domain. `CFM_F_SOLO=1` reruns each body alone at its
  pair position, so interaction = pair − solo.
- Run: λ = 0.1, h = 0.1, n_a = 8000, dt = 0.02, R_D = 4.5, φ = 2/3. The
  first p–n axial runs used a domain that grew with separation; the solo
  baseline replaced them.

**Superseded by §15.17:** every number in this section was measured
600 steps (12 time units) after a cold start. The neutron's self-force takes
~150–200 time units to settle (−15000 → −5000 at λ = 0.1), so these are
transient values. The settled curve is in §15.17.

**Self-forces of isolated bodies (the problem):**
- The neutron pushes itself toward its south pole at **0.64 photon-momenta
  per capture**. Its through-channel takes in at the south and emits 80% out
  of the north (§15.15). The maze ejects at c relative to a ball moving at
  ~2c, so photons leave faster than they arrive and momentum out exceeds
  momentum in. It is a rocket.
- The proton's self-force is 0.04 per capture, also southward.
- In a balanced field (φ = 0.5) the neutron's emission is N/S symmetric, yet
  its self-force is still +0.09 per capture. Part of it comes from the
  body's own unexplained N/S asymmetry (§15.15).
- A free nucleon accelerating itself in a uniform field is not something
  Mathis describes. This needs a decision before bodies are allowed to
  move.

**Interaction, p (−z) and n (+z), axial** (force per unit time toward the
other body; noise about ±50):

| sep | proton toward n | neutron toward p | closing rate (sum) |
|---|---|---|---|
| 2.0 (envelopes touching) | +532 | −2057 | **−1525** |
| 3.0 | +413 | +656 | **+1068** |
| 4.0 | +117 | +1597 | **+1713** |

- **The proton is attracted to the neutron at every separation,** decaying
  with distance. The neutron is attracted at 3–4 and repelled at contact.
  Together that is a closing force at range and a separating one at contact:
  a bound pair with a standoff somewhere between separations 2 and 3. It
  emerges from the photon traffic alone.
- **Not Newtonian:** the forces on the two bodies are unequal (an open field,
  cc.pdf). So the pair as a whole drifts as well as binding.
- **Caveats:**
  - one seed, one density;
  - the interaction is a 5–15% difference of large self-forces;
  - the neutron's interaction has not yet started to fall off at separation
    4 (the domain can't go further);
  - envelopes overlapping below separation 2 are untested.

### 15.17 A free deuteron holds together (2026-10-01)

**User decision (b):** only interaction forces move bodies. Each body's
isolated self-force, measured in the same field and domain, is subtracted.
Subtracting the pair's mean instead (session 35) would leave most of the
neutron's self-force (15–30× the proton's) as a fake relative force.

**Engine:**
- `DsmcEngine::set_body_centers(ctx, centers)` translates bodies between
  steps. It rewrites the body buffer and the shell kinematics the ball
  keyframes come from, and recomputes the nearest-body map after a move of
  more than h/4. The escape sphere stays at its construction centre
  (`domain_ctr`; it used to follow the body centroid every step).
- Orientation and level phases are untouched. The body's own velocity is not
  added to its ball (≪ c).
- **Gate `moving_body_follows`:** after a 1.0 shift the ball orbits the new
  centre, the capture rate is unchanged (278.8 → 279.9 per step) and the live
  count is unchanged (domain fixed).

**Report `report_deuteron`:**
1. Self-force per class, body alone at the centre, after a warm-up of
   `CFM_D_CALWARMT` = 250 then `CFM_D_CALT` = 150 time units.
2. The pair held for `CFM_D_FIXT` = 250.
3. Then free. Per step J_i = dp_i − F_self,i dt; v += J/M − damp·v dt.
   Translation is along the pair axis only.
4. `CFM_D_FIXCOM` = 1 (default) evolves only the separation and keeps the
   centre fixed. The open forces push the pair as a whole; letting it drift
   took the neutron toward the domain edge, where its self-force differs
   from the calibrated value.
- `report_pair_force` gained `CFM_F_BLOCK` (force trace by block, warm-up
  included).

**Field settling (what invalidated §15.16):**
- The isolated neutron's force along the axis relaxes from −15000 to a
  plateau.
  - At λ = 0.1 (two seeds, nearly identical): about −5000 by t ≈ 200.
  - At λ = 0.3: −8700 by t ≈ 180.
  - The time scale is about the same in time units at both densities, so it
    is not simple diffusion. Most likely the photon population's speed and
    spin mix relaxes as maze-processed photons replace the ambient. Open.
- The block-to-block wiggles (about ±10%, period ~30) repeat exactly across
  seeds. They are deterministic modulation from the body's rotation phases,
  not noise, so force averages should span whole periods.
- Settled self-forces at λ = 0.3, R_D = 4.5, φ = 2/3: proton −293, neutron
  −8700 per unit time (0.015 and 0.38 per capture), both toward the south
  pole. Repeat runs agree to 0.4%.

**Settled static p–n curve** (λ = 0.3, h = 0.1, n_a = 8000, dt = 0.06,
warm-up 250, average 150; proton at −z, neutron at +z; interaction = pair −
self-force, toward the other body):

| sep | proton | neutron | closing (sum) |
|---|---|---|---|
| 2.0 | −1095 | −2034 | **−3129** |
| 2.5 | −1356 | −1092 | **−2448** |
| 3.0 | −559 | +467 | **−92** |
| 4.0 | −152 (solo here) | +2234 (solo here) | **+2082** |

- Repulsive inside about 3.0 and attractive outside: a stable standoff.
- At separation 4 the solo-at-position baselines match the centre ones
  (neutron 8691 vs 8689), so there is no edge effect. The pull has not begun
  to decay by 4; a larger domain is needed to see the far tail.
- The proton is mildly repelled at every separation. The binding is carried
  by the neutron being drawn toward the proton's pole.

**Free deuteron** (same field, M = 7×10⁶, no damping, start at separation
3.6, 600 time units):
- **A clean bound oscillation about separation ≈ 3.05:**
  3.60 → 2.50 → 3.61 → 2.52 → 3.64.
  - Period ≈ 270 time units, consistent with the static stiffness:
    ω² = k/(M/2), k ≈ 3–5k per unit.
  - The amplitude holds with no damping (range 2.494–3.643).
  - The pair neither collapses nor separates.
- An earlier run at λ = 0.1 with M = 10⁶ (fast motion, transient
  self-forces) bounced at 2.4 and flew apart. The field could not follow the
  bodies, and the self-force subtraction was 2–3× off.

**Meaning and limits:**
- A proton–neutron pair holds together on photon traffic alone, with a
  standoff about 1.5 body radii across (envelope radius 1). Nothing in the
  model was tuned for binding.
- M is a free calibration knob. It sets the period, not whether the pair
  binds.
- The bodies are pole-on and axial with fixed orientation (no torque yet).
  That is one sign state at depth 0, one seed, λ = 0.3.
- There is no capacity limit yet.
- The neutron's jet crowds core cells (≈ 700 MAX_CELL overflow warnings).

### 15.18 Tritium and a first alpha (2026-10-01)

**What "no torque" means** (user question): the inner spins still run.
- Levels 9–12 turn at their Spin-mode rates. The ball rides them around its
  trace, and the maze frame sweeps with the level-9 phase (the sprinkler).
  That is the source of the deterministic force modulation in §15.17.
- What is fixed is each body's overall spin axis (and the inner rates). The
  torque on it is tallied (TALLY_SH_TORQUE) but not applied.

**Build:**
- `GpuOrient::PoleDown` (axis −z).
- `report_deuteron` now runs 2–4 body chains (`CFM_D_SEPS`, `CFM_D_ORIENTS`)
  and the `alpha` layout.
- Self-forces are turned with each body's orientation.
- `CFM_D_CONTACT`: hard elastic contact at centre distance 2, i.e. envelopes
  touching. It is on by default. Without it, bodies pass through each
  other, and overlapping envelopes give meaningless forces.
- `CFM_D_FSELF` reuses settled self-forces (each calibration is ~30 min at
  R_D = 6).
- All runs: λ = 0.3, h = 0.1, n_a = 8000, dt = 0.06, R_D = 6, φ = 2/3,
  M = 7×10⁶, no damping, fixed centre of mass. Settled self-forces at
  R_D = 6: neutron ≈ −7100, proton ≈ −200.

**Deuteron at R_D = 6** (control): bound. It oscillates between 3.05 and
3.48 about ≈ 3.26 (period ≈ 290) for 600 time units. The standoff moves
from 3.05 (R_D = 4.5) to 3.26; the binding does not depend on the domain.

**Tritium** (n–p–n on the axis, all pole up, gaps 3.05–3.26):
- **Without contact:** both neutrons close in. The lower one stalls at
  2.04 and starts to recede (gap 2.35 and opening). The upper one is driven
  into the proton (gap 0.5, overlapping, the run stops). The lower neutron's
  north jet pushes the proton up into the upper neutron, which beats the
  short-range repulsion.
- **With contact:** bound for all 600 time units.
  - Both gaps swing between 2.0 (contact, 9 contact steps in all) and about
    3.4, with the outer turning points creeping up (3.26 → 3.33 → 3.42).
  - With no damping, the field's fluctuations slowly heat the motion.
  - No ejection within 600 time units. That does not contradict Mathis's
    "one neutron is eventually kicked out": real tritium's half-life is 12
    years. A capacity rule is the real test.

**Alpha** (deut.pdf He sandwich, as interpreted here):
- Layout:
  - lower proton at (0, 0, −2.3), pole up;
  - upper proton at (0, 0, +2.3), pole down, so the protons face pole to
    pole;
  - neutron at (+2.3, 0, 0), pole up;
  - neutron at (−2.3, 0, 0), pole down (antiparallel).
- Each proton–neutron diagonal starts at 3.25, the deuteron standoff.
- **It splits into its two deuterons.**
  - Each p–n pair stays bound (2.76–3.26) and swings round to sit side by
    side.
  - The two deuterons push apart along the axis until they reach the
    domain edge at t ≈ 122 (p–p 4.6 → 7.0, n–n 4.6 → 9.6).
- **Reading:**
  - The model so far gives a molecule-like p–n bond at a standoff of ~3, not
    a fused contact bond. Near contact the p–n force is repulsive (§15.17).
    Nothing holds two deuterons together.
  - That fits deut.pdf: forming He4 needs a star's charge density, which
    presses the plugs together ("a plug that has been filled very
    forcefully"). In weak fields 2H only makes molecular bonds such as H–2H.
  - The test that follows: does the near-contact force turn attractive in
    a denser field (λ 0.1 → 0.05)?
- **Caveats:**
  - one interpretation of the sandwich: which deuteron is flipped, and the
    neutron axes;
  - fixed orientations (the deuterons might rather rotate into the
    seating);
  - start at standoff, not at contact;
  - one seed, one density.

### 15.19 The compact sandwich: contact holds in a denser field (2026-10-01)

**User's diagram of Mathis's He sandwich** (corrects §15.18's diamond):
- The two neutrons stand side by side between the proton discs and are
  antiparallel (each one's stronger pole points opposite the other).
- Both protons turn the same way about the nuclear axis (the user's reading;
  Mathis does not say).
- Charge enters the outer pole of each proton, leaves at its equator, and
  is channelled diagonally through the neutrons between the inner holes.

**Layout `CFM_D_LAYOUT=sandwich`** (`CFM_F_PAIR=pnnp`, `CFM_D_ORIENTS`
default `uudu`), compact, with every neighbour touching (contact distance 2):
- p (0, 0, −√3) and p (0, 0, +√3), both pole up;
- n (+1, 0, 0) pole up and n (−1, 0, 0) pole down.

**Run:** contact on, M = 7×10⁶, R_D = 4.5, h = 0.1, n_a = 8000. The run
stops when a body comes within 1.2 of the domain edge.

**λ = 0.3** (self-forces from §15.17):
- The core pushes apart from contact. The protons are driven out along the
  axis (≈ 2000–4000 each), and the neutrons spread to 3–4 from everything.
- The run stops at t ≈ 83 (proton at the edge).
- Expected from the §15.17 curve: p–n is repulsive near contact at this
  density.

**λ = 0.1** (dt 0.02; settled self-forces neutron −4280, proton −648):
- **Three bodies stay in contact for all 92 time units:**
  - n–n 2.00–2.09 (end 2.03);
  - down-neutron to top proton 2.00–2.06 (end 2.01);
  - the up-neutron drifts from the top proton (2.0 → 3.0).
- The bottom proton backs off to 3.2 from the up-neutron, the deuteron bond
  distance, and 4.2 from the down-neutron. It reaches the edge stop at
  t ≈ 92.
- The contact pair is a deuteron "turned over": the neutron (axis down)
  sits below the proton (axis up), so the neutron's intake pole faces the
  proton's south pole.

**Reading:**
- At 3× the density the near-contact force changes character. Contact
  holds instead of pushing apart, and an antiparallel neutron pair sticks
  together.
- This is the first sign in the model of a fused-type (contact) bond rather
  than the molecular standoff, appearing as the field gets denser. That is
  what deut.pdf requires for He4.
- It is not yet an alpha: the bottom proton leaves to bond distance.

**Caveats:**
- R_D = 4.5 is cramped for four bodies; the run ended at the edge stop.
- One seed. Orientations are fixed. The protons' same-sense spin is assumed.
- The run started from contact, so formation from apart is untested.

**Next:**
- a larger domain at λ = 0.1 (R_D 6; ~6 h with calibrations) so the
  bottom proton can settle or leave;
- the p–n force near contact at λ = 0.1 (static);
- λ = 0.05.

#### 15.19a The λ = 0.1 sandwich with room to move (R_D = 6)

Same as §15.19 at λ = 0.1, but R_D = 6. Settled self-forces at R_D = 6 are
neutron −6405 and proton −685.

**Only one contact pair survives:**
- **The up-neutron and the top proton stay in contact for all 139 time
  units** (2.00–2.07). Both are pole up, with the neutron below and to the
  side, so its exit (north) pole faces the proton's intake pole.
- Everything else comes apart:
  - the neutrons separate (2.0 → 3.07);
  - the down-neutron leaves the top proton (→ 4.4);
  - the bottom proton leaves everything (6.6 / 4.4 from the neutrons) and
    hits the edge stop at t ≈ 139.

**Revises §15.19's reading.**
- The n–n–p "core" there was a snapshot cut short by the cramped domain.
- The contact pair that holds is different in the two runs: down-neutron
  under the top proton there, up-neutron here. So no particular seating is
  favoured yet.
- What does hold up across runs: at λ = 0.1 one p–n pair stays in contact
  while at λ = 0.3 none do. Density makes p–n contact sticky, but not enough
  to hold the four-body sandwich.

**Not tested yet** (each could change this):
- free rotation, letting the bodies find their seating;
- higher density (λ 0.05);
- the other proton spin sense;
- formation from apart.

### 15.20 Rotation: gyroscopic nucleons (2026-10-02)

**Build (7f48679, e8b4895):**
- **Maze-capture torque about the body centre** now uses the photon's real
  lines of action: absorbed on its incoming line (the ball contact point, or
  its position at envelope entry) and re-emitted from the core surface.
  Before, the ball case used a single point and the envelope case had no
  torque at all. The tank release still tallies no momentum (unused here).
- **`DsmcEngine::set_body_poses(ctx, centers, Option<&[DQuat]>)`** sets each
  body frame; the spin axis is frame·Z.
- **Gate `turned_body_emits_in_its_own_frame`:** a proton turned to axis +x
  emits its disc about the new equator (0.668 / 0.463 becomes
  0.479 / 0.675).
- **`report_deuteron` rotation:**
  - The self-torque is calibrated with the self-force (body frame), and
    both are turned with the body each step.
  - L = L_s a + I ω⊥. The torque minus the self-torque changes L; the axial
    part is dropped (inner rates are driven). The axis turns with
    ω⊥ = L⊥/I.
  - L is then kept and only its axial part is reset to L_s. Rebuilding L
    from ω⊥ (the first version) decouples spin from tilt, and nothing
    precesses.
  - Offline check (torque 1000, L_s 8.75×10⁵): 0.66 rad of precession in
    600 time units against 0.69 theory. L_s = 0 tumbles.
- **Knobs:** `CFM_D_INERTIA` (I), `CFM_D_LSPIN` (L_s), `CFM_D_RDAMP`.
  `CFM_D_FSELF` takes force + torque (6 numbers).
- **L_s from the spin structure:** level 9, the spin about the pole, orbits
  at radius 1/8 at c, so L_s = M · (1/8) · c = 8.75×10⁵ for M = 7×10⁶.
  I = 0.4 M (solid sphere).

**Deuteron** (λ 0.3, R_D 4.5, start 3.6):

| L_s | result |
|---|---|
| 0 | The neutron's axis tumbles right over (z from +1 to −1 by t ≈ 270), the binding is lost, and the pair separates to 6.6. |
| 8.75×10⁵ | **Bound:** 2.47 ↔ 3.67 for 600 time units, period ≈ 270, as without rotation. Axes stay within ~10° of +z, with gentle precession. |

**Sandwich** (λ 0.1, R_D 6, rotating with the gyroscope; calibration at
R_D 6 gives neutron F −6429, τ_z −10453; proton F −660, τ_z −9677):

| top proton | result |
|---|---|
| same as the bottom (uudu) | As without rotation: the up-neutron and the top proton stay in contact (2.00–2.09, 146 time units) while everything else separates. Axes turn < 12°. |
| reversed (uudd) | Mirror-symmetric split into two deuterons: bottom p with the up-neutron, and the down-neutron with the top p. Each is in contact for ~90 time units, then slowly opens to its bond distance (≈ 3.2–3.3 by t ≈ 190). The deuterons fly apart (p–p 9.5). |

**Reading:**
- The gyroscope keeps the deuteron upright and bound.
- Over these times precession is too slow to reseat a nucleus: neither
  sandwich turns into a better arrangement.
- The two-deuteron split recurs in every alpha attempt. At λ 0.1, p–n
  contact is sticky, holding 90–150 time units, but the pairs relax to the
  molecular standoff. Nothing binds deuteron to deuteron.
- Next lever: density (λ 0.05).

### 15.21 Pre-built nuclei: a stability screen, and an alpha that compresses (2026-10-02)

**User direction:** the goal is a self-emergent visualization of nuclear
architecture, not reproducing fusion. Pre-build the best candidates, place
them in an ordinary (room-temperature class) field, and show they don't
break down on their own. Electrons should come in soon.

**Screen** (`report_deuteron`, `CFM_D_FREEZE=1`, `CFM_D_LAYOUT=custom`):
- Layout: `CFM_D_POS` (positions) and `CFM_D_AXES` (any spin axes).
- The bodies are held. After the 250 time-unit warm-up, each body's mean
  interaction force over 150 time units is reported. That is the measured
  force minus its frame-turned self-force, along with the self-torque.
- Each body's force is projected toward the cluster centre ("inward") and
  toward each touching neighbour.
- With hard contact, a layout whose forces are all compressive holds; any
  outward pull means it comes apart.
- About 25 minutes per candidate (λ 0.3, R_D 6), against hours of free
  dynamics.

**Results** (λ 0.3, φ 2/3, h 0.1, n_a 8000; settled R_D 6 self-forces:
neutron F (196, −116, −7097), τ (43, 127, −12099); proton F (−281, −164,
−198), τ (597, −102, −10896)). Inward force per body:

| candidate | layout | inward (+ = compressed) | verdict |
|---|---|---|---|
| D0 | deuteron at its standoff 3.26 | p −255, n +213 (net ≈ 0) | equilibrium (control) |
| A1 | compact sandwich, protons same sense | −1701, −2756, −948, −2179 | comes apart |
| A2 | compact sandwich, top p reversed | −574, −3680, −3706, −586 | comes apart |
| A3 | loose sandwich (p–n 3.2), same sense | −1369, −696, −800, −1344 | comes apart |
| A4 | loose sandwich, reversed | −1432, −1354, −1332, −1441 | comes apart |
| A5 | p–n \| n–p end to end, neutron north poles facing | p +112, n −7058, n −7065, p +111 | splits between the neutrons |
| **A6** | **n–p–p–n: neutron jets outward, protons hole to hole (south to south)** | **n +3764, p +1482, p +1423, n +3695** | **compressed: holds** |

**Mechanism:**
- A neutron's polar jet repels whatever it points at. In A5 the two neutron
  jets fire into each other (about 7000 each), and that splits every
  layout in which neutron jets point into the cluster.
- In A6 the jets point outward. Each neutron is drawn onto its proton's
  pole (its intake pole faces the proton), and the two protons are drawn
  together hole to hole, as in stack.html's helium, where "we simply let
  the protons meet hole to hole".
- A6 is the user's sandwich turned inside out: the protons in the middle,
  the neutrons as end caps. That differs from the deut.pdf diagram, where
  the neutrons sit between the protons, so it is worth checking against
  Mathis.

**Free run of A6** (M 7×10⁶, I 2.8×10⁶, L_s 8.75×10⁵, contact on, fixed
centre of mass):
- **The stack holds compressed for ~120 time units.** Every neighbour stays
  at contact (2.00–2.03), the axes stay within 5°, and each neutron keeps
  being pushed onto its proton (+3600–3700).
- **Then it buckles sideways.**
  - The lateral offset grows 0.02 → 0.27 → 0.53 (t 90–120) → 1.1 (t 180).
  - The column folds: the end-cap neutrons swing round toward each other
    (n–n 6.0 → 2.03 at t 180), and the four bodies then drift apart (run
    stopped at t 363).
- **Reading:** axial compression with no lateral restoring force is a
  column instability.
  - The screen tests only the inward force, not the sideways stiffness.
  - Mathis anticipates it (stack.html): "just as with a stack of plates, a
    stack of nucleons must become more unstable at greater numbers… A stack
    is among the least stable" configurations.
  - What should centre a neutron on a proton's pole is the polar intake
    vortex. With envelope intake (p = 1 anywhere on the envelope) nothing
    pulls charge, and so a neighbour, toward the axis.
- **Next:** a lateral-stiffness screen (offset one body sideways and read
  the restoring force), polar-focused intake, and the electron.

### 15.22 The electron and the hydrogen atom (2026-10-02)

**User direction:** sort out the electron, the hydrogen atom and H2 first,
then revisit helium once the recycling field is calibrated on those. The
user's point on the neutron jet: channelled charge should meet the next
baryon's polar vortex and pass through like water down a drain. Our maze
bodies have no pass-through channel: everything taken in is re-emitted at
the body's own exits, so the jet's axial momentum is dumped into the
proton. A through-charge channel (venus2.pdf) is the first item when we
return to helium.

**Mathis on the electron:**
- diatom.pdf: it does not orbit the nucleus. It circles the *pole* of one
  proton, "like a pingpong ball too big to go down the drain with the
  water"; electrons near the equator are "driven off by emitted charge",
  and those near the pole are "attracted by incoming charge".
- elec3.html / elecpro.html: it is a photon with only the level-9 axial
  spin.
- electron.pdf: south-pole electrons spin with the nucleus; north-pole
  electrons are bound "in half the amount" and are released first.

**Build (dc0cba7):**
- `ShellBody::lepton`: one ball of radius `radius` at the body centre,
  spinning about its axis at edge speed c, with no orbiting levels.
- `DsmcEngine::make_lepton(ctx, b, r)`: the body never takes photons in
  (keyframe intake flag closed), and its envelope is its own ball. Photons
  bounce off it with the body contact law.
- `report_hydrogen`:
  - a proton (maze, envelope intake) held at the origin, pole +z;
  - a free electron of radius `CFM_H_RE` and mass `CFM_H_ME`, moved by its
    contact impulses alone;
  - hard contact at 1 + r_e (it cannot enter the proton).
  - The report logs radius, latitude, and the radial / poleward force.

**First runs:**
- λ 0.3, n_a 8000, h 0.1, R_D 6, φ 2/3.
- Electron r 0.2 (≈ 900 photon hits per time unit), m = 3800 (M/1836 for
  M 7×10⁶).
- Spin +z; 250 time units held, then 300 free.

| start | result |
|---|---|
| equator (2.5, 0, 0) | Weak outward push (+5), then a slow drift outward; escapes at t ≈ 89. |
| north pole (0, 0, 2.5) | Same: pushed out (+3), escapes at t ≈ 86. |
| 45° north | Drifts out at about 50° latitude; escapes at t ≈ 129. |
| **south pole (0, 0, −2.5)** | **Captured.** Pulled in hard (radial −110 to −165 per unit time against ±5 elsewhere), it sits against the proton at r ≈ 1.2–1.3 and latitude −50° to −75° for the whole 300 time units (78 touches). |

**Reading:**
- The electron is bound at one pole only, the south, and pushed away
  everywhere else. That is diatom.pdf's picture: one pole, not the
  equator. It also matches electron.pdf's south-tight / north-loose
  asymmetry. Nothing was tuned for it.
- The south preference follows the proton's south-dominant intake.
  - §15.15 measured fresh intake S 0.110 / N 0.082 and net inflow at
    r = 1.5 of S +0.043 / N +0.008.
  - §15.15 also found that skew does not change with φ (it is
    body-intrinsic). So whether this south preference is Mathis's
    field-driven one is open; a φ = 0.5 control will tell.
- **Capture range:** strong pull right at the pole; weak forces (±5) by
  r ≈ 2.5 off the axis.

**Caveats:** one seed; the proton is held; r_e and m_e are scaled up from
true size (1/1800); the electron's spin sense has not been varied.

### 15.23 Hydrogen controls: the south-pole well is real but leaky (2026-10-02)

Same setup as §15.22 (λ 0.3, R_D 6, r_e 0.2, m_e 3800), proton held unless
noted. The hydrogen log now also gives the swirl force and velocity about
the proton axis.

| run | start | result |
|---|---|---|
| φ = 0.5 (balanced field) | south 2.5 | Captured at t ≈ 30, held to the end (300); south cap share 0.74 (0.51 at φ 2/3). |
| electron spin flipped | south 2.5 | Captured at t ≈ 45; flung at t ≈ 70 (speed 0.22), escapes. |
| start farther out | south 3.5 | Never pulled (forces ±7); random-walks out, escapes at t ≈ 114. |
| seed 777 (long run) | south 2.5 | Captured at t ≈ 45; flung at t ≈ 108, escapes. |
| same, fine log (3 tu) | south 2.5 | See the ejection sequence below. |
| start at the pole | south 1.3, seed 777 | Held ~120, drifts to −59°, flung at t ≈ 130. |
| free proton (moves, turns; report_deuteron "pe") | south 1.3 | Flung between t 30 and 60. |
| polar drain intake (aperture 0.5, 0.7) | south 2.5 | No pull at all; escapes. |
| polar drain 0.5 | south 1.3 | Pushed straight out (+14, +21 radial). |

**Readings:**
- **South preference is body-intrinsic.** It survives φ = 0.5 (stronger,
  if anything). In our model the side is set by the proton's spin sense,
  not by the field's photon excess as in diatom.pdf. Flipping the proton
  flips the side (the H2 layouts below rely on that).
- **Spin sense of the electron:** the flipped electron was flung, but so
  were two matched-spin electrons; one seed each, no verdict.
- **Capture reach:** between 2.5 and 3.5 proton radii at this density
  (Mathis: the Bohr radius is the limit of capture, not an orbit). The
  pull switches on inside r ≈ 2.
- **Why it leaks (fine log):** in the well the radial pull is −150 to
  −230, but the poleward (centring) force is only ±20 noise. The electron
  wanders down the cap; past about −60° the push turns equatorward (−30 to
  −70), and at −52° it takes one strong kick (poleward +147, swirl +108,
  radial +39 over 3 time units). That is the edge of the proton's swept
  emission. Residence times: ≥ 250, ≥ 270, ~30, ~65, ~30–60, ~120.
- **The pull is a shadow, not a drain.** With envelope intake the proton
  absorbs all round, and the electron sees ~700 hits per time unit at the
  pole against ~980 in open field. The polar drain absorbs too little to
  shadow and its re-emission pushes outward, so it binds nothing.
  Mathis's converging polar vortex (which would centre the electron) is
  not resolved at λ 0.3.
- **Lever:** density. The pull scales with density and the kick noise as
  its square root, so a denser field should deepen the well relative to
  the kicks (λ 0.1 next). Mathis: a lower charge density (temperature)
  weakens the minima and maxima.

**Build:** report_deuteron takes electrons ('e' in CFM_F_PAIR; CFM_D_RE,
CFM_D_ME; mass-weighted contacts and centre; electrons do not turn) and
both reports take CFM_*_INTAKE (env<p> | polar<aperture>). Electron
self-force in isolation: (−4.3, +2.9, −0.3) per unit time, zero torque.

### 15.24 H2 screens, a free H2 run, and the through-charge hole (2026-10-02)

**Mathis (diatom.pdf, figure 1):** H2 bonds pole to pole, never at the
equator. In his account, which combinations bond:

| combination | bonds? | Mathis's reason |
|---|---|---|
| electrons outside, "top-bottom" | yes, whatever the spins | a charge minimum between the atoms; the push comes from the outside poles |
| both electrons on the same side | only with equal spins (threaded screw) | |
| electrons between the protons | no | competing vortices drive the atoms apart |

The equal-spin para bond (combination 6) is the strongest. In our model
the electron sits at the proton's south pole (§15.22-23), so the
electron's side fixes the proton's orientation.

**Frozen screens** (CFM_D_FREEZE, λ 0.3, R_D 6, held 250 + 150 time
units). "p→p" is each proton's interaction force toward the other
(+ = together).

| layout | p-p distance | p→p (lower, upper) | electrons |
|---|---|---|---|
| e p↑ · p↓ e (outside; north faces north) | 3 | −418, −451 | held +180 |
| p↑ · p↓ (same, no electrons) | 3 | −358, −357 | – |
| e p↑ · e p↑ (both "bottom", parallel) | 3 | +77, −720 | held +177, +226 |
| p↑ · p↑ (parallel, no electrons) | 3 | +162, −873 | – |
| p↓ e · e p↑ (between; south faces south) | 4 | **+85, +85** | held +180, +177 |
| p↓ · p↑ (same, no electrons) | 4 | −25, −13 | – |

- Only electrons between the protons compress the pair: south faces south,
  each electron on its own proton. That is the opposite of Mathis's
  combinations 7-8.
- The south-south pair alone is neutral. The electrons in the gap supply
  the pull, by shading each proton's inner face.
- North-facing poles repel. In a parallel pair the lower proton's north
  pushes the upper hard (−873) while the lower is drawn up (+162).
  - That is the "hose into the drain" problem: a body absorbs the axial
    stream that hits its pole and keeps its momentum.
- Every pair also feels an opposite sideways force (about ±600 on the
  N-N pair), a shear, plus tilt torques of 100-900.

**Free H2 run** (the between layout, rotation on, 300 time units after
250 held):
- Neither electron escaped in 300 time units, the longest hold so far.
- At t ≈ 45 one electron hopped to the other proton. Both electrons then
  sat together (0.4-0.6 apart) on one proton's south pole.
- The protons drifted apart slowly: 3.98 → 4.53, faster near the end.
- Not bound yet.

**Through-charge hole** (7a5f744): `RoughParams::through_hole`, default 0.
- With envelope intake, a photon that enters within the hole radius of the
  spin axis is not taken in. It crosses on its own line and pushes
  nothing (venus2.pdf through charge; the user's "water down the drain").
- Gate `through_hole_passes_polar_entries`: a hole of 1/3 passes 6.3% of
  entries against the 5.7% polar-cap area.
- Proton self-force with the hole: (−261, −152, −248). Without it:
  (−281, −164, −198).

Screens with a hole of 1/3:

| layout | p→p without hole | p→p with hole |
|---|---|---|
| p↑ · p↑ (parallel) | +162, −873 | +149, −544 |
| p↑ · p↓ (north faces north) | −358, −357 | −283, −302 |
| e p↑ · p↓ e (outside) | −418, −451 | −301, −296 |
| e p↑ · e p↑ (both bottom) | +77, −720 | +134, −487 |

- The hole cuts the axial push by 20-40% in every layout but reverses
  none at radius 1/3.
- Electrons stay held with the hole (+172).

**Hydrogen with the hole:** electron started at the pole (r 1.3), matched
seeds, residence in time units:

| | seed 777 | seed 1234 | seed 49344 |
|---|---|---|---|
| no hole | ~130 | ≥ 300 | ~75 |
| hole 1/3 | ~84 | ~216 | ≥ 300 |

- No difference: residence is a broad distribution of order 100-300 time
  units either way.
- Every ejection leaves the same way, by wandering down the cap past
  −40° to −55° into the emission edge (§15.23).

### 15.25 Density holds the hydrogen atom; a second free H2 (2026-10-03)

**Hydrogen, denser field.** Electron started at the pole (r 1.3), 300 time
units free, seeds matched to §15.24's no-hole runs.

| field | seed 777 | seed 49344 |
|---|---|---|
| λ 0.3, n_a 8000 (§15.24) | lost ~130 | lost ~75 |
| λ 0.3, n_a 12000 | held 300 (one excursion to r 1.94, pulled back) | lost ~62 (via −52°) |
| **λ 0.1, n_a 8000** | **held 300**, polar cap 95% | **held 300**, polar cap 100% |

- At λ 0.1 the electron stays pressed to the proton (r 1.20-1.23, mean
  1.21) for the whole run. It never lifts off as it does at λ 0.3.
- When it wanders to −55° it comes back.
- Pull: −190 to −240 per unit time. Hits: ~600 per unit time against
  ~700 at λ 0.3, a deeper shadow.
- More photons alone (n_a ×1.5) helped one seed of two. A more
  collisional field (λ 0.3 → 0.1) made the well hold in both. This fits
  Mathis: denser charge (higher temperature) strengthens the minima and
  maxima.
- Caveat: two seeds, held proton.

**Second free H2 at λ 0.3** (seed 777, same layout as §15.24):
- Each electron stayed on its own proton for ~260 time units, then one
  escaped (run stopped at 267).
- The protons drifted apart again: 3.98 → 4.38.
- This confirms seed 49344: the electrons hold; the pair does not bind at
  λ 0.3.

**Free H2 at λ 0.1** (p↓ e · e p↑, rotation on, 300 time units free):
- Proton self-force at λ 0.1, R_D 6: (−357, −98, −663); self-torque
  (852, 10, −9659).
- Each electron stays on its own proton the whole run (r 1.20-1.28,
  latitude −54° to −80°): two stable hydrogen atoms.
- The atoms push apart steadily and faster as they go: proton distance
  4.00 → 4.47 (t 120) → 5.55 (t 210) → 7.33 (t 300).
- This layout does not bond at λ 0.1. Its λ 0.3 frozen screen (+85,
  compressive) does not carry over to the denser field.

**Frozen screens at λ 0.1** (proton self-force as above). "p→p" is each
proton's force toward the other (+ = together).

| layout | p→p at λ 0.3 | p→p at λ 0.1 | electrons at λ 0.1 |
|---|---|---|---|
| e p↑ · p↓ e (outside) | −418, −451 | −449, −437 | held +183, +190 |
| e p↑ · e p↑ (both bottom, parallel) | +77, −720 | **+385, −643** | held +181, +274 |
| p↓ e · e p↑ (between, d 4) | +85, +85 | −50, −42 | held +195, +193 |

- The between layout flips to a mild repulsion at λ 0.1, which matches
  its free run.
- The parallel ("threaded screw", combination 2) layout is the one moving
  toward binding as the field gets denser. The lower proton's pull rose
  5×, and the net separating push fell from ~640 to ~260.
- Electrons are held in every layout.
- User's reading (2026-10-03): pole-on protons should not push each other
  apart. The disc's outflow should swirl back to the poles as a cone
  vortex, whose wall (the ±30° emission edge) turns the partner's stream
  aside before it reaches the core. Our measured return flow is weak (≈5-10%
  of intake), so the partner's axial stream reaches the core and its
  momentum is absorbed.
- Proposed next: a flow-field picture (density + mean velocity on a slice
  through the axis, with arrival sources by emitter tag) for one proton and
  for a pole-on pair, to see whether a return cone exists.

### 15.26 Flow maps: what the gas does around held bodies (2026-10-03)

**Why:** the user cannot see inside the simulation and asked how the field
actually flows. Their picture: the disc outflow swirls back to the poles as a
cone vortex whose ±30° wall turns a partner's stream aside, so pole-on
protons should never push apart.

**Build:** `report_flowmap` (CFM_M_LAYOUT p | n | pp_par | pp_nn | pp_ss).
- Bodies are held on the z axis.
- After a 250 time unit warm-up, 80 photon snapshots are binned by (R, z),
  averaged over azimuth, 0.1 cells.
- Per cell: density, mean v_R / v_z / swirl, and the share last emitted by
  each body vs never emitted.
- The page is the "Proton Flow Map" artifact. scratchpad/build_flowmap.py
  turns the JSON into the page; preview_fm.py makes a PNG check.
- Runs at λ 0.1, n_a 8000, R_D 6 (43 MAX_CELL warnings at the core over
  the proton run).

**Single proton.** Net flow per unit time through a shell at r 1.3:

| band | net flow |
|---|---|
| equator ±30° | +3007 out |
| south cap | −1388 in |
| south 30-60° | −443 in |
| north 30-60° | −707 in |
| north cap | +35 |

- Net flow through any shell balances to < 1% of the 17 340 captures per
  unit time.
- In net terms this is Mathis's recycling: in at the poles (south about 2×
  north), out at the equator. The circulation closes within about 2 radii.
- Density is about half of ambient at the surface and 0.8 at r = 3.
- The south pole is a converging drain (up to +0.3 c into the pole; ~25%
  of it is the proton's own earlier emission).
- The north cap hides a narrow axial jet out (+0.11 c just outside;
  inside the envelope the core ejects up the axis) inside a sheath of
  inflow.
- The disc swirls with the spin (up to 0.15 c) and tilts south.

**Parallel pair (sep 3):**
- The gap is a channel: density ~0.34, upward flow ~0.3 c on the axis.
- Gap composition: ambient 35-40%, lower body 30-47%, upper body 20-28%.
- The lower proton's north becomes a net outflow (+390 at r 1.3, +1260
  at r 2), absorbed by the upper proton's south intake (−1200).
- The upper proton's north cap stays ≈ 0, so nothing balances the
  stream. This is the frozen-screen push (−643).

**North faces north (sep 3):**
- The two axial jets meet head-on: v_z goes +0.54 → 0 at the midpoint →
  −2.2 near the upper body.
- They spray sideways in the mid-plane (v_R up to +0.1 at R 0.4-1.0).
- Each jet reaches the far proton (16-23% far-body photons next to each
  north pole), hence the mutual repulsion.

**Neutron:**
- It emits a hollow cone around its north pole near 45° (north 30-60°
  band +3271), swirling at 0.15 c.
- Both polar axes draw in (north axis −0.16 c).
- South intake comes mostly through 30-60° (−1437 to −1915); the equator
  is quiet.

**Where the north jet comes from** (λ 0.3 check, body 0 tallies):
- Not the maze. Every proton emission leaves the ball within ±30° of the
  equator (maze outcomes all "escaped").
- It is the ball's own motion. Sampled every step in the body frame:

| ball distance from axis | share of time | mean v_z |
|---|---|---|
| 0.25-0.5 | 0.50 | +0.95 c |
| 0.5-0.75 | 0.50 | −0.96 c |

- The nested level 10-12 orbits carry the ball in a single poloidal loop:
  up near the axis, down farther out. Speed is 1.6-2.0 c.
- EjectC emission is v_ball + c·dir, so the core sprays up the middle and
  down the outside: a smoke ring turning north through the axis.
- Net momentum is zero over a cycle, but the gas sees a fountain up the
  north axis and a drain into the south pole. The spin sense picks the
  direction.
- Inside the envelope the axial upward drift is +1 to +2.4 c at both λ.
  - At λ 0.3 it stays inside: the north cap draws in, −0.16 c at z 1.2.
  - At λ 0.1 it leaks out as the weak jet: +0.07 to +0.11 c.
- Mathis's picture is in at both poles, out at the equator: a double loop
  symmetric about the equator. The model's single loop is the source of the
  proton's north-south asymmetry (the south-pole electron, the north-axis
  push). It comes from the inner-level kinematics (ShellBody levels 10-12),
  not from the field.

**Reading:**
- The pole-on repulsion between protons comes from the proton's narrow
  north axial jet, which the partner absorbs.
- The neutron already emits a cone, the shape of the user's vortex wall;
  the proton does not.
- Question for the user: should the inner-level orbits carry the ball in
  one poloidal loop at all? Options: emit at c in the body frame without the
  ball velocity; or a level arrangement whose ball motion is symmetric about
  the equator. Mathis: "taking them in at their poles and emitting them
  (most heavily) at their equators" (diatom.pdf).

### 15.27 Body-frame emission: polar lows, a dense disc, and pole-on attraction (2026-10-03)

**Experiment switch:** `MazeSpeed::EjectRest` (maze_mode bit 9; knobs
CFM_M_SPEED / CFM_D_SPEED / CFM_H_SPEED = rest).
- The maze emits at c along its exit direction in the body frame. The
  ball's centre velocity and spin are not added.
- Default stays EjectC. Adopting this switch is the user's decision.
- Mathis: c is "the speed at which it is ejected by the baryon"
  (charge3.html). EjectRest reads that as relative to the baryon; EjectC
  reads it as relative to the inner ball's surface.

**Single proton, λ 0.1** (same run as §15.26 otherwise):
- Ball kinematics are unchanged (the ±0.95 c loop). The emission latitude
  at the ball is still 100% within ±30°.
- Captures: 24 724 per unit time (17 340 with EjectC).
- Net flow by band at r 1.3:

| band | net flow |
|---|---|
| north cap | −2200 |
| north 30-60° | −4158 |
| equator | +14 759 |
| south 30-60° | −4125 |
| south cap | −2232 |

  It is north-south symmetric, about 5× the EjectC circulation.
- Density: equator 1.15 (r 1.3), 1.08 (r 2); over the poles ~0.71-0.73.
- Inflow into each pole at 0.24-0.30 c. Mathis's polar lows and equatorial
  disc, emergent.
- Self-force (λ 0.1, R_D 6): (+300, −18, +30), self-torque (−91, −54, +138).
  The axial rocket is gone (EjectC: (−357, −98, −663)); a sideways
  residual remains.

**Frozen pole-on pairs, λ 0.1, sep 3** (no electrons, + = together):

| layout | EjectC | EjectRest |
|---|---|---|
| p↑ · p↑ parallel | +385, −643 (with electrons, §15.25) | **+773, +820** |
| p↑ · p↓ north faces north | about −440 each (with electrons) | **+852, +834** |

- Pole-on protons attract in both orientations, as the user expected
  (2026-10-03: pole-on protons should essentially never push apart).

**Hydrogen, λ 0.1, EjectRest** (r_e 0.2, m_e 3800, held proton, 300 time
units free):

| start | result |
|---|---|
| south pole (r 1.3) | Held 300; pinned at r 1.20, latitude −77° to −88°; south cap 1.00 of the time. |
| **north pole (r 1.3)** | **Held 300**; r 1.20, +71° to +84°, pull ~ −215; north cap 1.00. With EjectC the north pole pushed electrons away. |
| equator (r 1.3) | Pushed out by the disc to r 2.47, worked down to the south pole, captured at t ≈ 80 (pull −69 → −217); held at r 1.20 from t ≈ 105 to the end (last-half mean r 1.200). |

- Either pole now captures. diatom.pdf: "the right spinning proton can
  capture at either pole".
- The equator start is the pingpong ball circling the drain: driven off
  the equator by emitted charge, drawn to a pole by incoming charge.
- The §15.23 leak (drifting down the cap into the emission edge) no longer
  appears in these runs.

### 15.28 Default switched to body-frame emission; sub-c levels (2026-10-04)

**User decision:** keep EjectRest on and revisit the earlier negative
results with it (66741fc).
- CFM_M_SPEED / CFM_D_SPEED / CFM_H_SPEED now default to rest; pass ejectc
  for the old behaviour.
- Gates keep their explicit settings.

**Sub-c levels:** `ShellBody::speeds` (edge speed of levels 9-12 as a
fraction of c, default 1), env CFM_LEVEL_SPEEDS in the reports.
- User question: Spin mode showed that a sub-c outer level turns the wide
  loop into one that precesses round the axis like a fan blade (the source
  of the early Atom-mode trace maps). Can the engine do that, or let the
  rates follow the field hits?
- Before this, every level ran at exactly c with fixed rates; hits do not
  feed back into the spin rates.
- `report_ball_loop` (CPU only) maps where the core ball spends its time
  and its axial velocity there.

| speeds (levels 9-12) | cov(v_z, distance from axis) | sweeps round the axis in 400 time units | loop shape |
|---|---|---|---|
| 1, 1, 1, 1 | −0.137 | 127 | up at r 0.25-0.5, down at r 0.5-0.75, \|z\| < 0.5 |
| 1, 1, 1, 0.5 | −0.137 | 64 | identical |
| 1, 1, 1, 0.05 | −0.137 | 6 | identical |
| 1, 0.5, 1, 1 | −0.137 | 127 | loop reshaped, top-bottom asymmetric |
| 1, 1, 0.5, 1 | −0.069 | 127 | correlation halved, more bands |
| 1, 0.05, 1, 1 | −0.138 | 127 | loop smeared over r 0.125-0.875 |

- Level 12 (the spin about the pole) only sets how fast the loop sweeps
  round the axis. The model's core already runs the fan blade: a vertical
  loop carried round the pole.
- The loop itself (up near the axis, down farther out) comes from levels
  10-11, and its sense survives every speed tried.
- With body-frame emission the loop no longer imprints its velocity on the
  emission. Sub-c levels now only move where photons are emitted from.
- Hit-driven spin rates (torque from field hits on each level) are not
  built. That is a design discussion: which level absorbs a hit's torque,
  and what restores c.

### 15.29 Caveat on §15.27: the core recaptures its own body-frame emission (2026-10-04)

**Found while rescreening:** EjectRest runs log a "dense cell" warning
(a cell above MAX_CELL = 2048 photons, ~250× ambient) almost every step.

| run | MAX_CELL warnings |
|---|---|
| EjectC proton flow map | 43 |
| EjectRest proton flow map | 9 321 |
| EjectRest parallel screen | 24 789 |
| EjectRest neutron calibration (killed) | ~14 cells per step; it crawled |

**Cause:** the ball runs over its own emission.
- EjectRest emits at c in the lab from the ball surface, but the ball moves
  at 1.6-2 c.
- The ball overtakes and recaptures its fresh photons through the
  ball-contact capture path, and re-emits them.
- The core handles 81 800 maze emissions per unit time against 24 700
  envelope captures (×3.3). With EjectC the ratio is ≈1.0 (λ 0.3:
  20 400 vs 19 800).
- So a dense cloud rides with the ball. It inflates the recycling (the 5×
  circulation) and may shape the dense disc.
- The §15.27 results (pole-on attraction, the either-pole electron) stand
  as observations but carry this caveat until rechecked.

**Fix under test:** `MazeSpeed::EjectSurface` (maze_mode bit 10; knob
value "surface").
- The photon leaves from the envelope (r = 1) along the maze exit
  direction at c, so the ball never meets it.
- It reads "c relative to the baryon" as leaving the baryon's surface.

**EjectSurface results, λ 0.1** (0 MAX_CELL warnings in every run):

- Proton flow map: core emissions equal envelope captures (23 900 per unit
  time each, ratio 1.0).
- Net flow by band at r 1.3:

| band | net flow |
|---|---|
| north cap | −2121 |
| north 30-60° | −4178 |
| equator | +15 425 |
| south 30-60° | −4284 |
| south cap | −2173 |

- Density: polar lows 0.73-0.76; equatorial ring 1.30 at r 1.3, 1.06 at
  r 2.
- So the strong symmetric circulation and the disc are real, not the
  recapture cloud.
- Proton self-force (−10.4, −14.1, +63.8), self-torque (9.5, 14.0, −7.6):
  essentially zero. No rocket, no residual sideways push.

| frozen pair (sep 3) | EjectC | EjectRest | **EjectSurface** |
|---|---|---|---|
| parallel p↑ · p↑ | +385, −643 (with e) | +773, +820 | **+591, +641** |
| north faces north | ≈ −440 each (with e) | +852, +834 | **+633, +638** |

- Tilt torques are 6-18 (EjectC: 100-900).
- Pole-on attraction survives without the artifact.
- **Default changed to EjectSurface** (2c22f58). EjectRest stays available
  but is flawed.
- The rescreen of the earlier negatives restarted with it (redo2.sh).
- The EjectRest hydrogen runs (§15.27) still need repeating with
  EjectSurface.

### 15.30 The neutron under surface emission: twin polar beams (2026-10-04)

**First attempt** (the neutron's calibration with EjectSurface): bursts of
19-50 overflowing cells.
- Every neutron emission is "trapped" by the maze and released along the
  pole.
- With EjectSurface they all left from the single pole point in exactly
  the axis direction: a pencil beam into one column of cells.
- Fix (1dd52e5): the exit point is spread uniformly over the polar opening
  (radius 1/3 of the envelope, the measured trace hole). The proton never
  takes this path (100% escaped).

**Neutron flow map, λ 0.1, EjectSurface** (0 warnings):
- Captures 30 415 per unit time.
- Maze outcomes are 100% trapped (128 940 upright, 357 759 flipped).
- Net flow by band at r 1.3:

| band | net flow |
|---|---|
| north cap | +15 317 out |
| north 30-60° | −3305 in |
| equator | −16 111 in |
| south 30-60° | −4290 in |
| south cap | +9453 out |

- In at the equator, out at both poles as collimated beams along the axis.
  The south beam is 4-6× ambient density at v_z ≈ −0.95.
- The neutron's self-force is (−2, −1, **−11 353**): the north beam is
  stronger, so the neutron is a rocket.
- Under EjectC the ball's motion smeared the release into a ~45° north
  cone.

**Deuteron screen** (p↑ below, n↑ above, sep 3.05, λ 0.1, EjectSurface):
- Proton −6978 (blown away from the neutron); neutron +878.
- The neutron's south beam goes straight into the proton's north pole.
- The deuteron, bound under EjectC (§15.17), is broken here.
- The remaining neutron rescreens (n-p-p-n, sandwiches) were stopped; they
  would be dominated by the same beams.

**Option under test:** `RoughParams::polar_release_normal` (maze_mode bit
11; CFM_D_POLAR / CFM_M_POLAR = normal).
- A trapped release leaves along the surface normal at its exit point on
  the polar opening: a cone of half-angle 19.5° instead of a parallel beam.
- Running after the H2 screens: deuteron screen and neutron flow map.
- How the neutron releases its trapped charge (axis, cone, opposite pole
  only as in neutron.pdf) is a modelling choice for the user.

### 15.31 H2 under surface emission: every layout compresses (2026-10-04)

Frozen screens (λ 0.1, R_D 6, EjectSurface, protons with their surface
self-force, electrons r 0.2 / m 3800; 0 MAX_CELL warnings in each).
"p→p" is each proton's push toward the other (+ = together).

| layout (diatom.pdf) | sep | p→p, EjectC (§15.25) | **p→p, EjectSurface** | electrons |
|---|---|---|---|---|
| e p↑ · e p↑ both bottom, same spin (comb. 2) | 3 | +385, −643 | **+477, +727** | held +180 (outer), +100 (between, on the upper proton) |
| e p↑ · p↓ e outside (comb. 1/6) | 3 | −449, −437 | **+561, +556** | held +176, +178 |
| p↓ e · e p↑ between (comb. 7/8) | 4 | −50, −42 | **+372, +393** | held +160 each |

- Every layout is compressive on every body. Mathis's two bonding
  layouts are among them.
- Tilt torques are 14-24.
- The between layout (Mathis: no bond) also compresses, but at sep 4. The
  separations differ, so these are not a ranking.
- The free runs decide (queued: outside, then both bottom; rotation on,
  300 time units).

### 15.32 A bound H2 molecule; the neutron as a pipe (2026-10-04)

**Free H2, electrons outside** (e p↑ · p↓ e, diatom.pdf combinations 1/6):
- λ 0.1, R_D 6, EjectSurface, rotation on (I 2.8e6, L_s 8.75e5), protons
  M 7e6, electrons r 0.2 / m 3800.
- 250 time units held, then 300 free; 0 MAX_CELL warnings.

| distance | range | last-quarter mean |
|---|---|---|
| proton-proton | 2.00 .. 3.00 | 2.43 |
| each electron to its own proton | 1.200 .. 1.300 | 1.200 |
| electron-electron | 4.37 .. 5.60 | 4.80 |

- **The molecule is bound.** The proton distance oscillates with a period
  of about 150 time units: 2.98 → 2.02 (envelopes touching) → 2.83 → 2.07
  → 2.57 at t 270.
- Each electron rides its own proton's outer pole the whole run (latitude
  −70° to −82° in that proton's frame).
- No drift apart; the same layout under EjectC pushed the protons apart
  (−440 each).
- First self-held H2 in the DSMC engine. The free run of the both-bottom
  layout (comb. 2) is running.

**Neutron, user's picture (2026-10-04):** "not a high-powered laser beam,
more akin to a wide, leaky pipe".
- Cone release (polar_release_normal, 19.5°):
  - neutron self-force −10 546 (axial: −11 353);
  - deuteron screen: proton −4037, neutron +1489 (axial: −6978 / +878);
  - neutron map: in at the equator (−16 724), out north +19 804 / south
    +8 368.
  - The spread helps a little; the north-south imbalance remains.
- **Through release** (`polar_release_through`, maze_mode bit 12): a
  trapped photon leaves by the pole it was heading toward on entry: in one
  side, out the other, in its own direction of travel.
  - With the cone, the neutron's self-force falls to (−15.7, −5.7, +18.1),
    from −10 546.
  - The rocket is gone; intake and release balance by themselves.
  - But the deuteron screen gets worse: proton −10 254, neutron −178.
  - The neutron now funnels the field's southward-moving photons out of
    its south pole, straight into the proton's north drain, with nothing
    balancing them from below. The hose-into-the-drain problem, with the
    neutron as the hose.
  - Open for the user: the neutron release rule. The H2 and proton results
    do not depend on it.

**Free H2, both bottom** (e p↑ · e p↑, comb. 2; same settings):
- The protons stay bound, oscillating 2.98 → 2.05 → 2.43 → 2.05 (range
  2.00-3.00, last-quarter mean 2.22).
- The outer electron stays on its pole (r 1.200).
- The middle electron (between the protons, on the upper one's south pole)
  is squeezed out into the mid-plane (latitude −3°) and driven off
  sideways. It reached the domain edge at t 223, which stopped the run.
- So the proton bond does not need the electrons ("mainly along for the
  ride", water2.pdf). An electron caught between two bonded protons is
  expelled.

### 15.33 The recycling electron; the pass-through neutron map (2026-10-05)

**User idea (2026-10-04):** the electron should be "a tiny proton with its
own flow in and out", a weaker recycling field. Two electrons between the
protons might break H2 if their disc outputs collide or scatter charge out
of the proton vortex.

**Build:** `ShellBody::lepton_disc_deg` (CFM_E_DISC, degrees; 0 = off).
- A recycling lepton takes in every photon reaching its surface.
- It re-emits each at c from its surface into its equatorial disc of that
  half-width, random azimuth.
- Momentum and torque are tallied like an envelope capture.
- Run with 5°.
- Self-force (λ 0.1, R_D 6): (+0.8, +2.0, −0.3), zero torque.

**Hydrogen** (λ 0.1, surface emission, recycling electron):
- South start: held 300, r 1.20, south cap 1.00.
- Equator start: driven off and escaped at t ≈ 171; it never reached a
  pole (the plain electron under EjectRest worked round to the south pole;
  one seed each).

**H2 frozen screens with recycling electrons** (protons' push toward each
other):

| layout | plain electrons (§15.31) | recycling electrons |
|---|---|---|
| between (sep 4) | +372, +393 | +403, +383 |
| outside (sep 3) | +561, +556 | +577, +553 |
| both bottom (sep 3) | +477, +727 | +447, +740 |

- No effect. At r_e 0.2 the electron's cross-section, and so its recycled
  flow, is ~4% of the proton's.
- The electrons-between bond is not broken by electron discs at this
  strength.
- The free both-bottom run (§15.32) did expel the electron caught between
  the protons, so the in-between position is dynamically unstable even
  though the frozen forces compress.

**Pass-through neutron flow map** (polar_release_normal + through, λ 0.1):

| band | net flow at r 1.3 |
|---|---|
| north cap | +14 189 |
| equator | −16 718 |
| south cap | +14 145 |
| north / south 30-60° | −4724 / −4678 |

- The beams are exactly balanced, hence the zero self-force.
- Equatorial intake splits evenly between the poles: a reversed proton (in
  at the equator, out at both poles), not yet a south-in / north-out pipe.

**Hydrogen, plain electron, surface emission** (λ 0.1, 300 time units; 0
warnings):

| start | result |
|---|---|
| south pole (r 1.3) | held 300; r 1.20, south cap 1.00 |
| north pole (r 1.3) | held 300; r 1.20, latitude +77° to +88°, pull ~ −215; north cap 1.00 |
| equator (r 1.3) | driven out by the disc to r 3.3 within 15 time units, past the capture reach; escaped at t ≈ 99 |

- Either-pole capture survives the move from EjectRest to EjectSurface.
- The surface disc is stronger, so an equatorial electron is thrown
  beyond the poles' reach instead of curling round to a pole. diatom.pdf:
  "electrons passing near the equator of the proton will be driven off by
  emitted charge".

**Long free H2** (electrons outside, seed 777, 600 time units free, same
settings as §15.32; 0 warnings):
- Proton distance stays within 2.00-3.00 for all 600 time units (mean
  2.39 over the last quarter).
- The oscillation is damping: swings 2.0 ↔ 2.9 early, 2.25 ↔ 2.6 by
  t 450-570, around ~2.4.
- Electrons stay on their outer poles throughout (r 1.200-1.300).
- The H2 bond reproduces on a second seed and over twice the time.

### 15.34 Neutron orientation screens: the user's sideways-neutron alpha (2026-10-05)

Frozen stability screens (CFM_D_FREEZE, custom layouts), λ 0.1, n_a 8000,
h 0.1, R_D 6, 250 time units held + 150 measured, surface emission,
neutron release = pass-through cone (CFM_D_POLAR=normal_through, self-force
≈ 0: (-15.7, -5.7, +18.1), self-torque (-4.1, -12.4, +3.3)). One seed each,
0 MAX_CELL warnings. "Toward" = force along the line to the partner
(+ = pushed together). Screens now also print the torque vector and the
direction it turns the spin axis (torque × axis). Untilted bodies read
6-42 (noise).

Mathis background (re-read): the neutron takes in at its poles and leaves
by the opposite pole, never the equator (neutron.pdf, deut.pdf); it
channels at most 0.685 of a proton, ~0.34 per neutron in He4 (deut.pdf);
in He4 the neutrons are posts that stop same-spin, hole-to-hole protons
turning (stack.html, oxygen.pdf); neutrons turned pole-along-axis overload
the through channel and blow the cap protons off (deut.pdf, heavy water).
In our engine the neutron takes in mostly at its equator (the envelope
takes everything; its polar beams sweep the polar inflow away) and runs at
about a proton's throughput through ~6% of its surface, so it acts as a
reversed proton: drain at the equator, sprayers at the poles.

| screen | layout | result |
|---|---|---|
| ppT | proton edge into proton hole (Mathis's plug), centres 3 apart | socket proton pushed off −673, plug drawn in +484: drifts apart slowly |
| npT_eq | neutron equator faces proton pole (user), 3 apart | **both pulled together**: p +915, n +731 |
| npT_pole | neutron pole into proton equator, 3 apart | proton driven off −2458 (beam), n +82 |
| alphaU | user's alpha: same-spin protons at z ±1.8, neutrons at x ±1.25 with axes ±y (beams out through the mid-plane) | **compressive on all four**: p +3595 / +3692, n +4018 / +4064 |
| alphaU_tilt | same, top proton tilted 15° toward +x | still compressive; top proton **turned back upright**, torque 220 (axis pushed toward −x) |
| pp_tilt | bare proton pair, pole-on, 3.6 apart, top tilted 15° | weakly together (+259 / +338); torque 32 = noise, no restoring |
| alphaM | Mathis's sandwich: same positions, neutron axes ±z (antiparallel) | protons pushed **out** (−444 / −312) and sideways off the neutrons; neutrons in (~+4000) |
| alphaM_tilt | same, top proton tilted 15° | top proton **tipped further**: torque 1904, axis pushed toward +x |

Reading:
- The engine's neutron binds a proton where drain faces drain: neutron
  equator to proton pole. Pointing either neutron beam at a proton drives
  it away (npT_pole here, the axial deuteron of §15.30-15.33).
- The user's sideways-neutron alpha is the first helium candidate that is
  compressive on every body, and it stiffens the protons against tilt
  (220 vs 32 bare): Mathis's post argument (stack.html), reproduced with
  the neutrons turned 90° from his drawing. With his drawing the neutron
  beams hit the tilted disc and tip it over (1904): his own overloaded
  case (deut.pdf), since our neutron runs at full rather than 0.34 strength.
- Mathis's basic edge-into-hole plug does not hold here: the plug is drawn
  in but the socket is pushed harder. Absorbing a stream pushes the
  absorber; the larger-nucleus architecture depends on this plug, so it
  stays an open question for later.
- Next: free runs with rotation (CFM_D_INERTIA, CFM_D_LSPIN) of the
  equator-to-pole deuteron and the sideways alpha; then the
  neutron-strength tests (polar-only neutron intake, per Mathis), He3 as
  p-n-p (wig.pdf), bare pp/nn free runs (should come apart), and an
  emitted-angular-momentum tally as a magnetic-moment check (n/p = −0.685).

**Free runs** (same field, release and self-forces; rotation on: mass 7e6,
CFM_D_INERTIA 2.8e6, CFM_D_LSPIN 8.75e5; 250 time units held, then 600
free; seed 49344; 0 warnings):
- *Deuteron, neutron equator facing the proton pole*: **bound for all 600
  time units**. Distance 2.00-3.00 (last-quarter mean 2.34), oscillating
  with 5 contacts; both axes hold (proton +z, neutron +x). Watch: a
  sideways (x, along the neutron axis) force on the proton grows
  steadily, ~0 to +1380 by t 600, with its torque 20 → 290.
- *Sideways-neutron alpha*: closes to contact (neutrons touching, n-n
  2.0-2.3; each neutron touching both protons; p-p 3.5-4.0) and **holds
  compact for ~250 time units**. Then the neutrons slide out of the stack
  along their own axes (max |y| 0.03 at t 150 → 0.22 at 240 → 1.18 at 300
  → 1.96 at 330, e-folding ~30 time units). The neutrons' inward force
  reverses at t 330, their torques jump to ~2500, they tilt (axis z 0.1),
  and the cluster comes apart (stopped at t 426, n-n 8.9).
- Reading: the sideways alpha is compressive and tilt-stiff, but has no
  restoring force along the neutron axes, and a slide along them grows.
- Seed 777 (positions logged): the deuteron is again **bound for 600
  time units** (2.00-3.00, last-quarter mean 2.55); the pair shears along
  the neutron axis (relative offset 1.7 by t 510), with a restoring
  x-force building on the proton (−1700) and the pull along the line
  fading to ~0 at the largest offset. The alpha holds compact to ~t 180,
  then the two neutrons slide out in OPPOSITE directions, each backward
  along its own axis (toward its own south pole: n1 axis +y → y −1.0 at
  t 240, n2 axis −y → y +0.9), torques ~1500-4700, apart by t 358.
- Slide screens (frozen, compact alpha: protons z ±1.9, neutrons x ±1.0
  touching; q9):

| layout | neutron shift along axis | y-force on neutrons | protons |
|---|---|---|---|
| antiparallel, unshifted | — | −20 / +9 | in +3857 / +3936 |
| antiparallel, sheared (each toward its own south, ±0.5) | opposite | **−1553 / +1548: further out** | in +3750 / +3824 |
| parallel (both +y), both shifted −0.5 | same | −703 / −692 | in; **pulled after the neutrons −1777 / −1763**, both tilting their facing poles toward them (torque ~400) |

  The antiparallel shear is field-driven (stiffness ≈ −3100 per unit
  shift): each neutron in the cluster is pushed toward its own south. With
  parallel axes the protons follow faster than the neutrons run, so the
  neutrons are pushed back relative to the protons (≈ +2100 per unit) and
  the protons re-centre on them; only the cluster as a whole is pushed
  (common mode, removed by FIXCOM). Next: free runs of the parallel alpha
  (q11), after the user's head-to-tail neutron screens (q10: n-n head to
  tail vs north-north, and the alpha with the neutron pair along x; the
  user's spin-cancel idea).
- Head-to-tail alpha (q10; neutrons at x ±1.0 with both axes +x, north of
  one facing south of the other): compressive on all four, protons
  +2284 / +2400, neutrons only lightly together (+279 / +221). The bare
  n-n screens failed on a script error (proton self-force given for a
  neutron-only run) and are re-queued (q12, after q11).
- Parallel-neutron alpha, free (q11, seeds 49344 / 777): compact to
  ~t 200, then the neutrons shear apart in OPPOSITE directions along y
  (n1 +y, n2 −y on both seeds), tilt ~0.1-0.25, and the cluster breaks
  (stopped t 395 / 351). The screens above shifted both neutrons the
  same way (the stable, common mode); the failing mode is the
  antisymmetric shear of the two sideways neutrons past each other, and
  it does not depend on whether their axes are parallel or antiparallel.
  Next (q13, after q12): free runs of the head-to-tail alpha, whose
  neutron axes lie along the n-n line, so no beam runs along the shear.
- Bare neutron pairs, poles facing across a 2.5 gap (q12, frozen):
  head to tail (north of one facing south of the other) +136 / +168;
  north facing north +207 / +208 (both pushed together). Facing neutron
  beams do not push the pair apart: they meet in the gap and spray
  sideways, as the EjectC proton jets did (§15.26). The user's
  spin-cancel idea (2026-10-06) predicts head to tail binds better; here
  north-north is slightly stronger, a difference near the noise of one
  seed, so no spin-pairing effect is resolved.
- Head-to-tail alpha, free (q13, seeds 49344 / 777, nearly identical):
  comes apart fast. Released compressive (p +2305 / −2471, neutrons
  lightly in), the protons fall onto the touching neutrons and the
  elastic contacts wedge the neutrons apart along x (n-n 2.0 → 2.58 by
  t 60). Once the gap opens the neutrons are pushed apart (+650, then
  +1170 at n-n 3.5) and the protons too (−1760 / +1630 at t 90): the
  facing beams now meet in the open gap and spray up and down into the
  protons' poles. Stopped t 228 (p-p 9.6).
- Alpha status: all three free alphas fail (sideways antiparallel ~t 250
  and parallel ~t 200 by neutron shear; head to tail ~t 60-90 by wedge
  and spray). Common factor: our neutron runs at a full proton's
  throughput through two narrow beams; Mathis has 0.685 at most, ~0.34
  per neutron in He4. Candidate levers (user decision): neutron strength
  (polar-only neutron intake per neutron.pdf, or a per-neutron capture
  fraction), inelastic body contacts, whole-nucleus spin about the axis.

### 15.35 A weaker neutron: the outer spin bats charge away at the equator (2026-10-07)

User decision (2026-10-07): weaken the neutron mechanically, by contact,
not by a capture probability. Mathis: the neutron draws charge in at its
poles (neutron.pdf) and channels at most 0.685 of a proton (deut.pdf,
from the magnetic moments).

Built `Intake::PolarDeflect { aperture }` (CFM_D_INTAKE_N / CFM_M_INTAKE_N
= deflect<a>, neutrons only via `RoughParams::intake_neutron`). A photon
reaching the envelope within distance `a` of the spin axis goes in (to the
maze, as before). Anywhere else it is batted off the outer spin: a sphere
of the envelope radius turning about the axis with signed equatorial
surface speed = level-12 sign × speed fraction (ballkeys [48].w), using
the rough contact law the core ball uses; the momentum and torque go to
the body and the photon is put back outside. Deflections are counted in
the through-hole tally (`hole_pass`). Everything that gets in still runs
the maze and leaves by the polar release (pass-through cone).

Lone neutron flow maps (λ 0.1, surface emission, pass-through cone,
0 warnings). A lone proton takes in 23 892 per unit time; the old neutron
(whole-surface intake) 28 719 (1.20 × proton). Net flow just outside the
envelope (r 1.3):

| opening a | intake | / proton | deflected | N cap | equator ±30 | S cap |
|---|---|---|---|---|---|---|
| 1/3 | 1 260 | 0.05 | 22 399 | +108 | −41 | +149 |
| 0.6 | 4 596 | 0.19 | 19 057 | +1 259 | −329 | +1 206 |
| 0.8 | 10 286 | 0.43 | 14 010 | +4 359 | −1 790 | +4 426 |
| 0.95 | 19 210 | 0.80 | 6 684 | +9 230 | −7 728 | +9 168 |
| old (whole surface) | 28 719 | 1.20 | — | +14 189 | −16 718 | +14 145 |

- Intake follows the openings' share of the surface (1 − √(1 − a²):
  0.057 / 0.20 / 0.40 / 0.69) times the ~24 000 photons reaching the body.
- Mathis's 0.685 falls at a ≈ 0.915: the outer spin bats charge away
  within ~24° of the equator. With openings the size of the release holes
  (1/3) the neutron is nearly inert (density 0.93-0.99 of ambient around it).
- The beams scale with intake; the shape stays the pass-through neutron's
  (both poles out, in mostly at mid-latitudes).
- Opening 0.915 confirmed: intake 16 362 = **0.685 × proton**; deflected
  8 955; beams +7 620 per pole at r 1.3 (equator −5 360, mid-latitudes
  −4 100 each); self-force ≈ 0 (−1.5, −11.7, +15.6), self-torque ≈ 0.

Screens with the 0.685 neutron (q16; frozen, λ 0.1, one seed; compact
alpha = protons z ±1.9, neutrons x ±1.0 touching):

| screen | full-strength neutron (§15.34) | 0.685 neutron |
|---|---|---|
| deuteron, neutron equator to proton pole (3 apart) | p +915, n +731 | **p +401, n +588** (together) |
| deuteron on axis (neutron beam into proton pole) | p −10 254 (pass-through cone) | p −4 385, n −89 (apart) |
| sideways alpha, compact | p ~+3 900, n ~+5 100 | p +2 502 / +2 566, n +3 576 / +3 581 (all in) |
| same, neutrons sheared ±0.5 along y | neutrons pushed further out ±1 550 | **±435 further out** (3.5× weaker); neutrons turned about z (torque ~390) |
| Mathis's sandwich, compact | (§15.34 at x ±1.25: p −444 / −312) | p −2 771 / −2 724 (out), n ~+3 550 |

- The weaker neutron keeps everything that held (equator-to-pole
  deuteron, compressive sideways alpha) and cuts the shear drive 3.5×,
  but does not remove it. Mathis's layouts (on-axis deuteron, sandwich)
  still push the protons away: a beam into a proton pushes it, at any
  strength.
- Free runs with the 0.685 neutron (q17; rotation on, 600 time units):
  - Sideways alpha, seeds 49344 / 777: compact to ~t 180, then the same
    antisymmetric slide (n1 −y, n2 +y, drifting outward), protons
    squeezed to p-p ~2.3 as the neutrons leave, apart at t 416 / 410
    (full strength: 426 / 358). Weakening the neutron 1.75× does not
    delay the failure.
  - Read with positions: the two neutrons move opposite ways on opposite
    sides of the axis, i.e. the pair starts to turn about the nuclear
    axis (sense set by the neutron orientation: antiparallel and parallel
    turn opposite ways) while nothing holds them on a circle, so they
    spiral out. The user's point (2026-10-07): the polar vortex and the
    nucleus as a whole should be free to rotate about the axis; in the
    model each body's spin rate is driven (the axial torque is measured
    and dropped) and the cluster has no co-rotating frame.
  - Equator-to-pole deuteron: **bound for 600 time units** (2.00-3.00,
    last-quarter mean 2.38), pulled together throughout (+400 to
    +1 800); the same slow shear along the neutron axis (relative offset
    1.5 by t 600) with a restoring force building (−1 200 on the proton).
- Next (q18): torque screens (each body's spin-up torque about its own
  axis and the cluster's torque about z, now printed) for the sideways
  alpha and Mathis's sandwich; and the user's channel-fed sandwich:
  narrow-opening neutrons (deflect 1/3, ~0.05 × proton alone) fed by the
  protons' through-holes (CFM_D_HOLE 1/3), upright and tilted 15°.

### 15.36 Rotation torques; the channel-fed sandwich (2026-10-08)

User ideas (2026-10-07): (1) the polar vortex and the whole nucleus
should be free to turn about the axis, maybe driven by the incoming
photons' spin (photons in one pole, antiphotons in the other, same sense
in absolute terms); (2) in Mathis's sandwich the neutron posts should be
fed only by what passes through the protons' poles minus the disc, so a
neutron can never blow a proton off with another proton's leftovers.
In the model: each body's spin rate is driven (the axial torque was
measured and dropped); a captured photon gives the body its momentum
(lever arm r × p) but not its own spin; intake is not species-selective;
and our protons pass nothing through (everything leaves by the disc), so
the sandwich's neutrons fed themselves from the ambient field.

Screens now print each body's spin-up torque about its own axis and the
cluster's torque about z (orbital + bodies' own). Frozen, λ 0.1, compact
alpha (protons z ±1.9, neutrons x ±1.0), one seed (q18):

| screen | spin-up torques | cluster torque about z | forces |
|---|---|---|---|
| sideways alpha, 0.685 neutron | +6 / −1 / +4 / +7 | −19 | all in (p ~+2 530, n ~+3 580) |
| Mathis's sandwich, 0.685 neutron | +8 / −1 / +5 / −6 | −2 | p out (−2 771 / −2 724), n in |
| **channel-fed sandwich**: neutrons deflect 1/3 (narrow openings), protons' through-hole 1/3 | +6 / −1 / −1 / −8 | +8 | **all in: p +799 / +828**, n +2 579 / +2 572 |
| same, top proton tilted 15° | −8 / 0 / −1 / −5 | −6 | all in (p +747 / +814); **tilt pushed back** (torque 44, axis toward −x) |

Self-forces for the channel-fed run: proton with hole (+2.6, −4.0, +45.4),
neutron with narrow openings (+2.8, +3.3, +21.0); torques ~0.

- No net drive to spin any body or turn the symmetric cluster (all
  within noise): the turning of the neutron pair in the free alphas is an
  instability, not a driven rotation. (Photon spin is not handed to the
  bodies, so the user's spin mechanism is untested.)
- With the neutrons fed through the protons instead of from the ambient
  field, Mathis's sandwich is compressive on every body and turns a tilted
  proton back: the first time his layout holds in a screen. Two changes
  at once (narrow neutrons, proton holes); control queued.
- **Channel-fed sandwich, free** (q19; rotation on, 600 time units,
  seeds 49344 / 777, 0 warnings): **HOLDS on both seeds**, the first alpha
  of any layout to survive a free run. Neutrons stay touching (n-n
  2.00-2.05 throughout) and in contact with the protons (p-n 2.0-3.4);
  protons stacked at p-p 3.5-4.1; all axes within ~4° of upright. The
  only motion is a slow rocking of the neutron pair along z between the
  protons (seed 49344: n1 z −0.33 / n2 z +0.92 at t 390, back by t 600),
  which does not grow. Intakes: protons ~20 500-21 300, neutrons 480-1 310
  each (a lone narrow neutron takes 1 260).
- Control (frozen, narrow neutrons, **no** proton hole): also all in,
  p +1 015 / +1 090, n ~+2 800. So the protons' through-hole is not what
  makes it compressive, and the neutrons are fed little beyond a lone
  narrow neutron. What holds Mathis's sandwich is posts that do not fire
  strong beams into the protons (the user's "a neutron should never blow
  a proton off"); the channel feeding is not yet doing work.
- Free runs (q20, 600 time units, rotation on):
  - Narrow neutrons, **no** proton hole (seed 49344): **holds** like the
    fed sandwich (n-n 2.00-2.06, p-p 3.5-4.0, axes within ~4°; neutron
    intakes 420-1 360). The hole is not needed.
  - Neutrons with opening 0.72 (self-force (−20.7, −6.4, +56.3)), plus
    the hole, seeds 49344 / 777: neutron intake in the cluster
    6 000-7 000 each (~0.3 × proton, Mathis's per-neutron He4 figure).
    The neutrons stay locked together (n-n 2.00) but both protons are
    driven straight off along the axis (p-p 3.85 → 5.3 at t 150 → 8.7 at
    t 270), symmetric, no shear or tilt; stopped t 289 / 291.
  - So the sandwich holds only with near-inert posts (~0.05 × proton);
    between 0.05 and 0.3 a post's beams turn from holding the protons to
    driving them off. Mathis has the He4 neutrons channeling ~0.34; in
    this engine a beam into a proton pushes it at that strength.
- Next: flow maps of the holding and the 0.685 sandwich (slice, q21,
  published to the user's server), then He3 screens (q23: p-n-p with the
  neutron as a hub per wig.pdf, axis along z and sideways) and the
  deuteron with the narrow neutron.

### 15.37 Slice flow maps of the alpha; result pages on the user's server (2026-10-08)

report_flowmap now takes CFM_M_LAYOUT=custom (CFM_M_CLASSES, CFM_M_POS,
CFM_M_AXES) and CFM_M_SLICE = w: instead of averaging round z it bins the
slab |y| < w on (x, z) (vr holds v_x, vphi holds v_y; bodies carry x and
axis_x/y). The page draws slices unmirrored. Built pages are copied to the
user's home server (futaba, Caddy, https://mathis.nnt042.com/cfm/,
Authelia-gated; scratchpad publish.sh).

Maps (bodies held, protons z ±1.9, neutrons x ±1.0 touching, Mathis's
sandwich axes, slab 0.4, 240 snapshots, 0 warnings):
- **Holding alpha** (neutrons deflect 1/3 + proton hole): protons take in
  20 800 each and keep their own recycling (disc lobes at the equator,
  outer-pole drains); neutrons take in ~960 and deflect ~20 200 each (a
  thin low-density rim round each). Nothing streams between bodies.
- **0.685 neutrons**: each neutron takes in 13 400 and fires it from both
  poles; the dense beams (to ~2× ambient) run up and down into the facing
  halves of the protons, which now absorb 26 300 each (+5 500) and are
  pushed off. The proton discs are weaker.
- Into-page velocity: noise everywhere (no coherent swirl, no braiding of
  the two neutron beams) with the bodies held and not turning.

### 15.38 He3 and the deuteron with the near-inert neutron (2026-10-09)

Frozen screens with the neutron that holds the alpha (deflect 1/3,
~0.05 × proton alone; self-force (+2.8, +3.3, +21.0)), λ 0.1, one seed
(q23). "Toward" = along the line to the partner (+ = together).

| screen | proton(s) | neutron | spin / cluster torques |
|---|---|---|---|
| He3 per wig.pdf: same-spin protons z ±2.05, neutron between, axis along z (the hub) | **+636 / +720** toward the neutron | 19 (squeezed evenly) | all ≤ 4 |
| He3, neutron lying sideways (axis x) | **+712 / +785** | 44 | all ≤ 1 |
| deuteron, neutron equator to proton pole (3 apart) | −8 | **+578** | ≤ 13 |
| deuteron on axis (Mathis's layout) | −87 | **+408** | ≤ 2 |

- He3 is compressive in both orientations: each proton is pushed onto the
  middle neutron.
- With the near-inert neutron the deuteron closes in **both** orientations
  (net closing force +570 equator-to-pole, +321 on axis): the neutron is
  carried into the proton's polar drain while the proton barely notices
  it. Mathis's on-axis deuteron, which every stronger neutron pushed apart,
  now pulls together.
- So one neutron model (polar openings the size of its release holes,
  outer spin bats the rest away) now gives an alpha that holds, a
  compressive He3 and a closing deuteron in either orientation. Its
  throughput (~0.05 × proton) is far below Mathis's 0.685.
- Free runs (q24; rotation on, 600 time units, 0 warnings):
  - **He3 (hub), seeds 49344 / 777: holds** on both. Neutron in contact
    with both protons the whole run (p-n 2.00-2.08), p-p 4.00-4.10, all
    axes within ~1° of upright, lateral drift ≤ 0.06.
  - **Deuteron on axis: bound** (2.00-3.00, last-quarter mean 2.37),
    axes upright.
  - **Deuteron equator to pole: bound** (2.00-3.00, mean 2.32); the slow
    shear along the neutron axis seen with stronger neutrons is gone
    (lateral ≤ 0.15).
- Flow maps (q25, bodies held, azimuthal; published to the user's page):
  - He3: protons take in 23 150 each and keep disc + both polar drains;
    the inner poles draw from the gap round the neutron (inflow toward
    the contact points); the neutron takes in only ~400 (lone: 1 260) and
    deflects ~19 800. No stream along the axis between the protons.
  - Deuteron on axis (centres 2.5): the proton's north pole drains the gap
    past the neutron (north cap −1 960, south −1 590 per unit time at
    r 1.3); the neutron (intake 1 080, deflects 21 450) sits in that
    inflow and is carried in. Mathis's "baryons carried into the charge
    stream like debris in wind" (deut.pdf), literally.
- With the near-inert neutron every light nucleus tried so far holds:
  deuteron (both orientations), He3, alpha (Mathis's sandwich). Next:
  flow maps of He3 and the deuteron (q25); then candidates the user can
  pick from: tritium (Mathis: two neutrons feeding one proton from
  opposite sides should be unstable), bare p-p and n-n (should come
  apart), He3/alpha with a bound electron, and lifting the 4-body limit
  for lithium and up.

### 15.39 Engine check: bare pairs and tritium (2026-10-10)

The user's gate: if the engine pushes every pair together, stop and
brainstorm. Free runs, 600 time units, rotation on (mass 7e6, I 2.8e6,
L_s 8.75e5), near-inert neutron (deflect 1/3), one seed unless noted (q26):

| pair | result | nature |
|---|---|---|
| p-p side by side (centres 3) | **apart**, 3 → 7.9 | right |
| p-p pole to pole, parallel (centres 3) | **bound 600 time units**, 2.0-3.0 (mean 2.45), pulled together +1 000 to +1 960, axes never tip | **wrong**: no diproton |
| n-n pole to pole (antiparallel, 2.5) | ~+12 (noise), drifts 2.5 → 2.26 | roughly neutral |
| n-n side by side (2.5) | ~+25, drifts to ~2.1-2.3 | roughly neutral |
| tritium n-p-n on axis, seeds 49344 / 777 | **holds** both: neutrons pulled onto the proton +700 to +1 300, proton nearly unforced | bound (radioactive, 12 y) |

- **The diproton fails the check.** Facing drains pull two bare protons
  together as hard as the deuteron, so H2's bond (§15.32) does not need
  its electrons here. Mathis (stack.html): two protons hole to hole are
  held only under pressure and are "free to turn"; turned, "the two charge
  fields hit eachother and we have repulsion". Ours never turn: no torque
  at the aligned pose, a 15° tilt shows none either (§15.34 pp_tilt), and
  the gyroscopic spin keeps them upright.
- Brainstorm list (for the user): a tipping point at larger tilt
  (metastable pair needing a kick); agitation (bodies very heavy and stiff
  next to the field's hits: mass, I, L_s are our choices); bond strength
  vs distance (nature: deuteron weakly bound, diproton not at all);
  species-selective poles (photons in south, antiphotons in north); photon
  spin handed to the bodies (the user's vortex torque).
- Tilt sweep (q27, frozen, pole-on pair 3 apart, top proton tilted toward +x):

| tilt | torque on the tilted proton | along the line |
|---|---|---|
| 15° (§15.34) | 32 (noise) | together |
| 30° | **135, back toward upright** | together +467 / +663 |
| 60° | **203, back toward upright** | top +581; bottom pushed sideways (−468 x), −33 |
| 90° (= edge into hole, §15.34 ppT) | 18 | bottom −673, top +484 (apart) |

  No tipping point: the field turns a tilted proton back into line, so the
  bare pole-on pair is genuinely stable here.
- Reading: the engine binds drain facing drain and pushes emitter into
  drain apart, nearly the reverse of Mathis's architecture (edge into hole
  is his main bond; hole to hole holds only under pressure). The specific
  cause: a body that absorbs a stream is pushed by it. Mathis's sockets
  pass charge through (venus2 through charge, "water down the drain"), so
  the momentum passes on. The proton through-hole (§15.24, CFM_D_HOLE)
  does that for polar entries and was on in the alpha that held.
  Prediction: with the hole, the diproton weakens or parts and the
  edge-into-hole plug holds. Running (q28).
- Through-hole result (q28/q29; proton hole 1/3, self-force (+2.6, −4.0,
  +45.4)): **prediction refuted.**

| pair | without hole | with hole |
|---|---|---|
| p-p pole to pole, frozen | +591 / +641 | +479 / +502 (together) |
| p-p pole to pole, free 600 tu | bound, mean 2.45 | **still bound**, 2.0-3.0, mean 2.41, axes upright |
| edge into hole, frozen | socket −673, plug +484 | socket −456, plug +427 (near neutral, still not bound) |
| deuteron on axis, frozen | p −87, n +408 | p −52, n +400 |

  Passing polar entries through trims the facing-drain pull ~20% and the
  socket's push ~30%, but changes no sign. The diproton stays bound.
- Open for the user: the remaining candidates are agitation (mass, I,
  L_s), force-vs-distance ordering (deuteron vs diproton), species-
  selective poles (photons in south, antiphotons in north), and photon
  spin handed to the bodies (the user's vortex torque). In this gas model
  every attraction found so far is a shadow (two drains facing, a gap
  emptied); the diproton's facing poles are exactly that.

### 15.40 Photon spin torque (the user's vortex idea): measured (2026-10-10)

User option 1 (2026-10-10): does the photons' own spin, handed to the
body that takes them in, turn the protons (Mathis: photons in at the
south, antiphotons at the north spin the same way in absolute terms)?
Built a tally: per body, the spin angular momentum of photons taken in or
deflected, by entry hemisphere and species, and of the photons sent out
(TALLY_SPIN_IN / _OUT; L = kappa m r^2 R_ph w with R_ph = 1/512, the
level-1 photon of a radius-1 body). Bodies held; it moves nothing.

Frozen screens (q30, λ 0.1, level-1 photons only, near-inert neutron),
per unit time, in each body's frame:

| body | net spin torque along own axis | across the axis |
|---|---|---|
| lone proton | +11.9 | 0.05 |
| p-p pole to pole | +17.9 / +10.5 | 0.03 / 0.06 |
| p-p north to north | +10.3 / +10.1 | 0.08 / 0.14 |
| deuteron, proton (axis / equator-to-pole) | +13.7 / +13.7 | 0.02 / 0.18 |
| deuteron, neutron | −1.4 / −0.1 | 0.05 / 1.06 |
| lone neutron | +0.1 | 0.05 |

- The pair-minus-alone part is a few units in every case, and the part
  that could tilt a body is ≤ 1. The aligning torque that holds the bare
  proton pair upright is 135-200 (§15.39). Photon spin, as modelled, cannot
  tip it, and it does not tell p-p from p-n.
- Incoming spin along the axis is positive in every entry/species category
  (S−, S+, N−, N+): most photons near a proton were last emitted by it, so
  their spins carry the body's own imprint, not the ambient helicity.
  Mathis's selective poles (S+ and N− only) would give +15 to +17 along
  the axis, the same size.
- Ceiling: L per photon = kappa R_ph |w| ≈ 8e-4 at level 1, so even
  ~23 000 captures per unit time all aligned give ≤ ~18. User's point
  (2026-10-10): the field should hold a mix of photon tiers (axial-only up
  to z-spinning); a level-k photon carries ~4^k times the spin (r 2^k,
  m 2^k), 64× at level 3, which would reach the aligning torque. Against
  that, Mathis puts the charge photon ~G (10^-10) times smaller than the
  nucleon (bbody.pdf, led.pdf), far smaller than our 1/512. Ambient
  photons are injected at level 0 today (emit_stiffness_level for
  emission); a tier-mix test needs the mean free path held fixed.

### 15.41 Where the push comes from; disc-on-disc collisions (2026-10-11)

User (2026-10-10): two facing polar drains should not pull each other
("two shop vacs hose to hose: only so much air to go around"); tilted
protons should run away, because more disc faces disc, the deflection
hits rise, and the altered momentum feeds back into the neighbour's core.
Two measurements, nothing moved (frozen screens, q31, λ 0.1, n_a 8000,
R_D 6, centres 3 apart, 150 time units after 250 of settling):

- TALLY_SRC_IN / _N / _OUT: the momentum and torque each body takes in,
  split by who emitted the photon last (0 never captured = fresh field,
  own, the partner), by entry hemisphere, and by whether the photon has
  hit a photon of the other body's emission since it was last emitted
  (FLAG_XHIT); plus the recoil of what the body sends out. The same table
  for the lone body (CFM_D_SRCCAL=1, saved in CFM_D_SRCDIR) is turned into
  the body's frame and subtracted. The rows add up to the net force the
  screen already printed.
- TALLY_XCOLL: photon-photon collisions by the two photons' emitters.

**The bare proton pair, pole to pole.** Lower proton, push toward the
partner per unit time, pair minus alone (the upper one mirrors it):

| source | photons, pair / alone | push |
|---|---|---|
| fresh field, inner side | 2037 / 3908 | +1167 |
| fresh field, outer side | 4261 / 3971 | +163 |
| the partner's photons (inner + outer) | 1683 + 167 / 0 | −871 |
| own recycled charge, inner side | 7436 / 8011 | +383 |
| own recycled charge, outer side | 7527 / 8026 | −258 |
| recoil of what it sends out | | +6 |
| total | | +591 |

- The inner side takes in half the fresh field it gets alone. The
  partner hands back almost the same number of photons (1850 for 1871
  missing) at the same push per photon (0.57), so that trade leaves only
  ~+300. All told the inner face takes in 6.4% fewer photons than alone
  (11 156 vs 11 919), the outer face 0.4% fewer: the bond is that 6%
  starvation of the facing side, a small leftover of flows of ±5400.
- The deficit is far larger than the partner's geometric shadow (its
  envelope covers 5.7% of the facing hemisphere): at λ 0.1 the partner
  drains the fresh field of the whole gap, and relabels it as its own.
- The emission recoil is nil (+6) and carries no torque (emission is
  radial). The proton's push is all in what it takes in, and it takes in
  over its whole surface (the lone proton: 3908 fresh photons per
  hemisphere, even).

**The rule, in numbers.** A body that takes in N photons and sends out N
at the same speed is neutral summed over all directions: it shadows where
it is dark and pushes where it is bright. The proton is dark along its
poles and bright along its disc, so the pole-on pull is the mirror image
of the equatorial push. Lower proton, as the top one tilts:

| top proton | fresh field (inner + outer) | partner's photons | own recycled | total |
|---|---|---|---|---|
| upright | +1330 | −871 | +125 | +591 |
| tilt 15° | +1339 | −935 | +149 | +556 |
| tilt 30° | +1379 | −1130 | +216 | +467 |
| tilt 60° | +1433 | −1959 | +489 | −33 |
| tilt 90° (disc at the pole) | +1429 | −2662 | +557 | −673 |
| side by side | +426 | −661 | −17 | −256 |

The shadow hardly changes; the partner's stream triples as its disc
swings round. Stream / shadow = 0.65 pole to pole, 1.55 side by side, and
passes 1 just under 60°.

**Axial deuteron (narrow neutron).** The proton is not starved (fresh
field inner side 3530 vs 3908; own recycled 7941 vs 8011): net −87, a
slight push away. The neutron is pushed in by +408: fresh field +2100 on
the facing side against −602 on the far side, the proton's photons −1946
facing and +845 on the far side, own +144, recoil −133.

**Disc-on-disc collisions and the tilt.**

| top proton | collisions between the two protons' emissions, per unit time |
|---|---|
| upright | 884 000 |
| tilt 15° | 886 000 |
| tilt 30° | 890 000 |
| tilt 60° | 867 000 |
| tilt 90° | 818 000 |
| side by side | 939 000 |

(of 45.9 million in all, 30.8 million fresh on fresh; deuteron p-n
71 000.) The count does not rise with tilt. It is taken over the whole
domain, and the crossed mark is set anywhere: more than half of each
proton's recaptured own photons carry it even on the far side, so neither
singles out the gap between the discs.

Torque on the tilted proton, + = turning its axis back into line, pair
minus alone:

| tilt | fresh field, facing side | own recycled, facing side | partner's photons | far side (fresh + own) | total |
|---|---|---|---|---|---|
| 15° | +30 | +35 | +9 | −10 | +64 |
| 30° | +57 | +70 | +23 | −15 | +135 |
| 60° | +86 | +133 | +36 | −53 | +202 |

Every large term restores. About half of the "own recycled, facing side"
torque is carried by photons that had hit the partner's emission (+17,
+39, +77 of the pair values): the deflected returns the user pointed to
do exist and do turn the body, but back into line. The untilted proton
is turned so that its facing pole follows the tilted one's (torque 48,
88, 63; from the partner's photons and its own deflected returns).

**Against Mathis.** stack.html: two protons hole to hole "align naturally
under pressure"; with the pressure off they "are again free to turn", and
if the discs turn "the two charge fields hit eachother and we have
repulsion"; the pair is not stable "since there is nothing to prevent
them from drifting and turning", and the neutrons are the posts that stop
it. So Mathis has the pole-to-pole pair seated (as the engine has), free
to turn (the engine restores it: 64, 135, 202), and repelling once turned
(the engine: past ~55°). The disagreement is the restoring torque, not
the pole-on pull. Note the free diproton run (§15.39) could not test
turning: with L_spin 8.75e5 a torque of 135 moves the axis 1.5e-4 rad per
time unit, 5° in 600.

**Drifting (q32).** The same upright pair with the top proton shifted
sideways (+x) at the same height; forces per unit time, pair minus alone:

| sideways shift | lower proton, sideways / along the axis | upper proton, sideways / along the axis | torque (lower / upper) | disc-on-disc collisions |
|---|---|---|---|---|
| 0 | 0 / +591 | 0 / −641 | 13 / 6 | 884 000 |
| 0.5 | +240 / +513 | −150 / −580 | 33 / 38 | 879 000 |
| 1.0 | +352 / +364 | −298 / −419 | 84 / 74 | 862 000 |
| 2.0 | +290 / +23 | −248 / −91 | 54 / 55 | 826 000 |

Each proton is pushed sideways back under (over) the other, by more than
the pull along the line of centres would give (sideways / axial 0.47 and
0.97 at shifts 0.5 and 1.0, against 0.17 and 0.33 for a central force),
and both are turned so that their facing poles point at each other. The
engine's proton pair is restored against drifting as well as turning: a
well in every direction tested, where stack.html has it free to do both.

Not yet known: why the intake torque restores (a body that absorbs over
its whole surface and emits radially gets its torque only from the
impact offsets of what arrives).

### 15.42 Pull against distance; the through-channel; a second GPU (2026-10-12)

User reframe (2026-10-11): the bound pole-on proton pair may simply be
H2, which only a chemical change breaks. diatom.pdf agrees with the
mechanism: one atom has "a charge minimum at the south pole" and the
other "will be pushed into it" (the starvation of §15.41); stack.html's
unstable pair is the fused nuclear one. Two things stay open: the pair
has no bond length (the free run bounces on hard contact, §15.39), and
the p-p pull is as strong as p-n. User idea for the first: the overlapped
recycling bubbles feed more charge into the exposed poles, some falls
through the channel, crosses the gap at a slight angle and hits the facing
side of the other proton, a push that could hold them slightly apart.

Frozen screens as §15.41, pole-on pair, by centre distance (envelopes
touch at 2.0): no channel (q33), through-channel of radius 1/3 (q33h,
CFM_D_HOLE, own lone-body table), and the axial p-n pair with the narrow
neutron (q34; 3.0 from §15.41). Mean push toward the partner per body,
per unit time:

| centre distance | p-p, no channel | p-p, channel 1/3 | ratio | axial p-n |
|---|---|---|---|---|
| 2.2 | +1823 | +1350 | 0.74 | +507 |
| 2.6 | +1031 | +784 | 0.76 | |
| 3.0 | +620 | +491 | 0.79 | +160 |
| 4.0 | +199 | +154 | 0.77 | +54 |
| 5.0 | +74 | +72 | | |

Lower proton, no channel, by source (pair minus alone):

| centre distance | fresh field, facing side | partner's photons | own recycled, facing side | fresh + own, far side | total |
|---|---|---|---|---|---|
| 2.2 | +1673 | −891 | +1179 | −173 | +1794 |
| 2.6 | +1397 | −937 | +668 | −137 | +995 |
| 3.0 | +1169 | −866 | +388 | −95 | +597 |
| 4.0 | +754 | −623 | +87 | −49 | +176 |
| 5.0 | +468 | −415 | +9 | −36 | +28 |

- **No standoff, with or without the channel.** The pull rises all the
  way into contact (×3 from 3.0 to 2.2). The partner's push levels off
  near −900; what grows fastest up close is the partner intercepting the
  proton's own returning charge on the facing side (+9 → +1179).
- **The channel trims the pull by 21-26%, a little more up close, but not
  by pushing.** The partner's-photon term is smaller with the channel
  (−759 against −891 at 2.2): what falls through one channel mostly falls
  through the other, which lies on the same axis, and is never taken in.
  The trim is a smaller shadow (fresh field, facing side +1313 against
  +1673 at 2.2), because a proton with a hole absorbs less. The user's
  slanted crossing stream is not visible at this opening.
- **Short range.** The pull falls about 3× per unit of distance beyond
  3.0 and is near zero by 5.0. The two protons of a pair differ by 45-90
  at every distance (self-force and lone-body table are measured at the
  domain centre; at 5.0 the bodies sit 3.5 from the boundary), which is
  the size of the error there.
- **Hierarchy still inverted.** The p-p pull is ~3.7× the axial p-n
  closing at every distance, with the same range. In the axial deuteron
  the proton is pushed slightly away at every distance (−43, −87, −73 at
  2.2, 3.0, 4.0) and the neutron does the closing (+1057, +408, +181).
- Collisions between the two protons' emissions: 951, 917, 883, 772,
  627 thousand per unit time at 2.2 .. 5.0.

**Second GPU.** The no-channel and p-n series ran on a second PC
(ISABELLE, RTX 5060 8 GB, same speed as the 3060: 47 min per screen
against 49). The test binary is self-contained, so the machine needs no
toolchain. Its repeat of the 3.0 run gave +597 / +643 against +591 / +641
here, every by-source row within a few units. New: `gpu::dsmc::guard`
(several pause files; hours and programs during which a run gives up the
GPU with exit code 75 or pauses; built in for ISABELLE: Mon-Fri
07:00-17:00 and Genshin Impact; `guard_check` for runners) and
`scripts/isabelle/` (job queue runner that asks guard_check before each
job, requeues a run that gave way, and never starts one that would cross
into the guarded hours).

**Standing down for people at the desk (2026-12-30).** On 12-29 a run gave
way to Genshin within seconds, but was started again as soon as the game
closed, and was still at full load when Final Fantasy XIV's updater was
opened an hour later, which the rules did not know. New built-in rules on ISABELLE, from
engine cfm96 on: (1) any mouse or keyboard input, or the screen coming on,
makes the run sleep in place before its next step, until there have been 30
minutes without input and the screen is off; no progress is lost, the GPU
memory stays taken; (2) Genshin and its launcher, FF XIV and its launchers,
and the Second Life viewers make the run exit and free the memory, and it
starts again only 30 minutes after they were last seen; (3) the runner
refuses engines older than cfm96. Only the time of the last input is read
(a system-wide counter Windows shows every process, which also works from
the runner's session), not what was typed or where. Not covered: a gamepad
in a program that is not listed, while the screen is off. Tested without a
GPU run by `guard_watch`, which calls the per-step check on its own.

### 15.43 Controls: isotropic emission and inert spheres (2026-11-15)

A review of §15.35-15.42 raised two controls that had never been run on
the pair screens.

1. A body that takes photons in and sends the same number out evenly, at
   the same speed, should feel no force from a neighbour. If it does, part
   of the pole-on pull is an artifact.
2. The neutron that holds the alpha (deflect 1/3) bats away ~95% of what
   reaches it. Does the alpha need a neutron at all, or only a ball?

New in `report_deuteron`:
- `CFM_D_MAZE=iso`: every body re-emits in a uniformly random direction
  (`MazeMode::Isotropic`, the §15.11 control), still at c from the
  envelope.
- Class letter `x` in `CFM_F_PAIR`: an inert sphere, a lepton-type ball of
  the full envelope radius that takes nothing in; photons bounce off it by
  the rough contact law. `CFM_D_XSPIN` = its spin sign (default 0, not
  turning).

Frozen screens at the §15.41 settings (λ 0.1, n_a 8000, R_D 6, 150 time
units after 250 of settling, one seed, 0 warnings). Lone-body self-forces:
isotropic proton (−1.8, −18.4, +9.5), inert sphere (−0.2, −8.8, +5.1).
Force toward the partner or the cluster centre, per unit time:

| screen | this run | same layout before |
|---|---|---|
| isotropic p-p, pole to pole, centres 3 | **+0 / +22** | +591 / +641 (disc, §15.41) |
| isotropic p-p, side by side, centres 3 | **+8 / +29** | −256 (disc, §15.41) |
| alpha with inert spheres for neutrons (protons z ±1.9, spheres x ±1.0) | protons **+1057 / +1181**, spheres +2540 / +2514 | protons +1015 / +1090, neutrons ~+2800 (narrow neutrons, no hole, §15.36) |

- **The engine has no spurious pair force.** Evenly emitting protons
  neither attract nor repel, in either layout, at λ 0.1. The residuals are
  the size of the calibration error noted in §15.42.
- **Every pair force comes from the shape of the emission.** In the
  isotropic pole-on pair the by-source rows still move (own emission,
  facing side +110 and far side −40 on the lower proton), but they sum to
  +0.2. The starvation of the facing side (§15.41) gives a net pull only
  because the proton is dark along its poles and bright along its disc.
  The angular profile the maze produces is the one lever behind the
  pole-on pull, the side-by-side push, the diproton and the missing bond
  length.
- **The alpha screen uses no neutron physics.** A ball that only reflects
  photons gives the same compression as the near-inert neutron; tilt
  torques are noise (20 and 8). The alpha of §15.36 and, very likely, the
  He3 and tritium of §15.38-15.39 show that same-spin protons facing pole
  to pole with passive spacers hold together. They do not test Mathis's
  neutron. At 0.3-0.685 of a proton's throughput the neutron's beams
  still drive the protons off (§15.35-15.36).
- The spacers add compression: ~+1100 per proton against ~+200 to +250
  for bare protons at centres 3.8 (§15.42, interpolated). With the
  spheres present each proton takes in ~25 400 per unit time (lone
  proton: 23 892). Mechanism not worked out; the by-source table for
  this layout is in the raw output.

Raw outputs and the queue script: `reference/ctl43/`.

**Mathis on what binds (checked 2026-11-15).** The engine has no gravity
term (the old Atom mode had `g_q`). quantumg.html: the proton's gravity is
9.81 m/s² against a charge acceleration of 1.48e18 m/s² at its surface,
falling as 1/r⁴ (0.00064 at 9e-9 m), which puts the crossover near 2e4
proton radii (~0.8 nm). Inside this domain (R_D 6) gravity is ~1e-17 of
the charge push, so it does not belong here; it belongs in a far-field
model at molecular distances. For the nucleus: strong.html, "We don't
have a strong force in the nucleus, we have gravity", because channelled
charge does not repel; grav4.pdf, the nucleons are "bound by charge
pressure from outside" and by the pressure differences at the poles that
also make the vortices; grav3.pdf, gravity is "the binding energy of the
charge field". The engine's pole-on pull (a starved facing side) is of
that kind. By scale the engine's bound p-p pair (centres 2-3, pull gone
by 5) is a nuclear-distance object, not H2.

Open, for the user:
- The neutron at Mathis's throughput.
- Whether the proton's emission toward its poles should change when a
  partner sits there (the diproton and the bond length both hang on it).
- A two-scale plan: this engine tabulates near-field force and torque
  against distance and orientation; a far-field model with gravity does
  the molecules.

### 15.44 The 0.685 neutron on the proton's through-channel (2026-11-15)

Question: every earlier run with the neutron at Mathis's throughput
(`deflect0.915`) pushed the protons off. None of them put the neutron's
beam on the proton's through-channel: §15.35 used the cone release and
no channel, the sandwiches had the neutrons off axis. A beam that is
absorbed must push; a beam that passes through need not.

Frozen screens, §15.41 settings (λ 0.1, n_a 8000, h 0.1, R_D 6, 250 tu
settle, 150 tu measure), neutron `deflect0.915`, `CFM_D_POLAR=through`
(parallel beam of radius 1/3, leaving by the pole the photon was heading
for), all bodies on one axis, axes parallel. Force along the axis,
+ = toward the cluster centre. 0 warnings. Raw output and the queue
script: `reference/ch44/`.

| Screen | proton(s) | neutron | proton captures/time |
|---|---|---|---|
| p-n, centres 3, proton channel 1/3 | −2060 | −99 | 21,700 |
| p-n, centres 3, no channel (control) | −5981 | −74 | 29,250 |
| p-n, cone release, no channel (§15.35) | −4385 | −89 | |
| p-n-p, centres 2.05, channels 1/3 | **+449 / +646** | −15 (net) | 19,300 |

Lone self-forces used: proton with channel (+2.6, −4.0, +45.4), torque
taken as 0; proton without (−10.4, −14.1, +63.8); 0.685 neutron with
through-release (+4.1, +6.4, +29.1), torque (−9.0, −0.7, +7.0), measured
in the first run.

What it shows:

- **The channel matters.** Same pair, same distance: the push on the
  proton falls from −5981 to −2060 when the beam has a channel to go
  down. The parallel beam with no channel is worse than the cone (−5981
  against −4385), as expected for a tighter beam that is all absorbed.
- **The deuteron is still pushed apart.** By source, on the proton
  (facing side + far side): neutron's photons −1759 + 1531 = −228; the
  proton's own emission coming back −2677 + 1522 = −1155; ambient
  −1310 + 680 = −630. So about a tenth of the remaining push is the
  beam; most is the proton's own emission returning to the facing side
  (7,036 photons per unit time against 5,144 on the far side), i.e. the
  beam fills the gap and scatters the proton's output back at it.
- **The on-axis He3 is compressive on both protons with the neutron at
  0.685.** This is the first cluster screen where a neutron at Mathis's
  throughput does not blow the protons off. The neutron sits at ~0 net
  (it is fed about equally by both protons: 3,846 and 3,836 photons per
  unit time through its facing poles, nearly all crossing). On each
  proton the neutron's photons sum to +1154 / +1280 toward the centre,
  against −410 own emission, −130 ambient, −120 from the far proton.

The He3 was at contact (2.05) and the deuteron at 3, so layout and
distance were confounded; the follow-up below separates them.
The proton "alone" columns are empty (self-force was given), so the
facing/far differences above assume a lone proton with a channel is
symmetric. The per-row N/S entry labels for crossed photons have not
been checked against the code; the totals match the screen forces.
These are frozen screens, not free runs; one seed.

**Follow-up (2026-11-16): distance check and on-axis alphas.** Same
settings, all protons with channel 1/3, self-forces given. 0 warnings.
Raw: `reference/ch45/`. Bodies listed from −z to +z; + = toward the
cluster centre.

| Screen | centres | forces toward the centre | sum along z |
|---|---|---|---|
| p-n | 2.05 | p +253, n −346 | +599 |
| p-n | 3 | p −2060, n −99 | |
| p-n-p | 2.05 | p +449, n ~0, p +646 | −212 |
| p-n-p | 3 | p −2054, n ~0, p −1891 | −144 |
| p-n-n-p | 2.05 | p −1, n +1067, n +1103, p +257 | −294 |
| n-p-p-n | 2.05 | n −293, p −1141, p −950, n −272 | −212 |

- **Distance decides, not layout.** The He3 that is compressive at
  contact is pushed apart at centres 3 with the same force as the
  deuteron there (−2054 / −1891 against −2060). So the hold is a
  contact effect: inward at 2.05, outward at 3. That is not a well with
  a standoff; between the two there is a point where the force changes
  sign, and it is an unstable one. The cluster holds if pressed
  together and comes apart if it opens past that point (not located).
- **At contact the deuteron half-holds.** The proton is drawn to the
  neutron (+253) but the neutron is pushed away from the proton (−346):
  the pair is driven along the axis toward the neutron's side (+599)
  and opens slowly (93 net). In the He3 the second proton cancels this.
- **p-n-n-p is the first on-axis alpha layout with nothing pushed
  out**: the two neutrons are pressed together hard (+1067 / +1103),
  mostly by their own emission returning on the outer side and by each
  other's beam (rows as labelled), and the end protons sit near zero
  (−1, +257).
  Weakly held ends, not a compressed cluster like the He3.
- **n-p-p-n fails on every body.** The outer neutrons' beams go through
  the near proton and land on the far one (from the far neutron: −920 /
  −1007), and the proton pair that attracts when bare (§15.42) is
  split (−1141 / −950). Neutrons belong inside, protons at the ends,
  for this neutron rule.
- **Unexplained net force.** The symmetric layouts carry −144 to −294
  along z (the +z proton is always held ~200 harder than the −z one).
  All axes point +z, so this may be real (a cluster with parallel spins
  has a preferred direction, like the lone bodies' self-force) or a
  self-force calibration error (proton torque taken as 0; the neutron's
  self-force measured alone may not carry over into a cluster). To
  check: flip one proton's axis, or re-measure with antiparallel ends.

Where this leaves the neutron question: at Mathis's throughput the
neutron can sit in a cluster, but only on the axis, inside, at contact,
feeding the protons' channels. Next: locate the sign change between
2.05 and 3 for p-n-p (two or three distances); free runs of p-n-p and
p-n-n-p from contact, which will show whether hard contact plus the
inward force is enough or whether jitter takes them over the edge; the
net-force check above.

**Free runs (2026-11-16).** From contact (centres 2.05), free in 3D
(custom layout), rotation on (mass 7e6, inertia 2.8e6, L_spin 8.75e5),
cluster centre held, 250 tu held then up to 600 free, seeds 49344 / 777.
0 warnings. Raw: `reference/ch46/`.

| Run | seed 49344 | seed 777 |
|---|---|---|
| p-n-p | **holds 600 tu**: p-n 2.000-2.085, p-p 4.01-4.10 | **holds 600 tu**: p-n 2.000-2.082 |
| p-n-n-p | end protons leave, stopped at t 250 | end protons leave, stopped at t 239 |

- **The on-axis He3 holds on both seeds with the neutron at 0.685**:
  the first free cluster with a neutron at Mathis's throughput. The
  protons rest against the neutron (27-28 contacts in 600 tu, last
  quarter mean distance 2.02-2.03), sideways drift stays under 0.03,
  axes within ~4° of upright (the proton tilts rock, largest 0.07,
  back to 0.03-0.05 at the end; no growth seen but 600 tu is short for
  it). Forces at the end as in the frozen screen (+393..+459 /
  +604..+679).
- **p-n-n-p comes apart the same way on both seeds.** The two neutrons
  stay pressed together (2.00-2.05 throughout) but the end protons, at
  about zero force at contact, drift out, and past ~2.1 the push grows
  (−400..−500 at 2.1-2.2, −1500 at 2.4, −2000 at 3.3). Consistent with
  the frozen screens: a weakly held end has no margin against the
  sign change just outside contact.

**How robust is the He3 (2026-11-16/17).** Same settings; frozen
unless stated. Raw: `reference/ch47/`. 0 warnings.

| Screen | proton −z | neutron | proton +z |
|---|---|---|---|
| p-n-p, centres 2.05 (above) | +449 | ~0 | +646 |
| p-n-p, centres 2.3 | −755 | ~0 | −565 |
| p-n-p, centres 2.6 | −1544 | ~0 | −1380 |
| p-n-p, centres 3 (above) | −2054 | ~0 | −1891 |
| p-n-p, 2.05, +z proton flipped (axis −z) | +461 | ~0 | +438 |
| free, released from 2.3 (rotation on) | apart: p-n 4.9 / 4.6 at t 172, stopped | | |

- The force changes sign within 0.25 of contact (between 2.05 and
  2.3). Released from 2.3 the He3 comes apart at once: the hold is a
  contact lock with a capture range of about a quarter of a radius, not
  a well.
- With the +z proton flipped the two protons read nearly equal
  (+461 / +438, against +449 / +646 with parallel axes), and the cluster
  still holds. So the uneven net force along the axis with parallel
  spins is physical (it follows the spin direction), not a self-force
  calibration error. Flipping a proton does not cost the He3 its hold.

**Two alpha layouts with the 0.685 through-release neutron (2026-11-17).**
Compact alpha: protons z ±1.9 (same spin), neutrons at x ±1.0, proton
channels 1/3. Raw: `reference/ch48/`. 0 warnings.

| Screen | protons | neutrons |
|---|---|---|
| Mathis's sandwich (neutron axes ±z; beams straddle the proton rims) | **−3985 / −3962 (out)** | +3463 / +3436 (in) |
| sideways, in line along x, head to tail (axes +x) | +1904 / +1981 (in) | +693 / +754 (in) |
| same, free (rotation on, seed 49344) | comes apart, stopped t 238 | |

- The sandwich with a beam half on the rim is worse than with the cone
  release (−2750 in §15.35): the rim takes the beam and is pushed off.
  The neutrons' pole intake at the disc edge does not hold the proton.
- The in-line sideways alpha is compressive on all four when frozen,
  but free it fails the same way as §15.34 q13: the protons close in
  (p-p 3.8 → 3.5 by t 50), the n-n contact opens (2.26 at t 50, 3.0 at
  t 90) and the neutrons are pushed out along x (n-n 8.3 at the stop).
  The end state is the two protons pole to pole at contact (p-p ~2.1)
  with one neutron still touching one of them: the diproton plus loose
  neutrons. The n-n pole-to-pole pull is +700 here against +1100 in the
  on-axis p-n-n-p, too weak to resist the wedge.

Status after §15.44: the only cluster that holds free with a neutron at
0.685 is the on-axis He3, by a contact lock with ~0.25 capture range.
No alpha layout holds. Every outcome in §15.34-15.44 turns on the
neutron's release rule (cone, parallel through-beam, near-inert), which
is a chosen rule, not derived; with §15.43 (isotropic emission gives no
force) this says the nuclear results are set by the emission and intake
rules we pick.

### 15.45 Trace bodies: copies of the spin trace instead of the sponge (2026-11-17)

User direction (2026-11-17): the engine had drifted into treating the
baryon as "a magic ball that takes in charge like a sponge and launches it
out the poles". The body should be the trace of one base solid through the
spin levels, its motion set by the charge that trace actually touches, and
the central gap should pass through charge without momentum. The §15 rule
"never a swept volume" was there to stop the magic ball, not to forbid
averaging: averaging the trace's hits to save compute is fine if it is
stated as such.

**What is averaged, stated up front.** The §15 ball (levels 1-8 collapsed
to radius 1/8, carried by levels 9-12) touches only ~3% of the photons
entering its envelope, at any affordable density, so its forces and its
recycling are tiny next to noise. `RoughParams::ball_copies` (M) tests
each body as M copies of its own ball, copy m being the same body at a
fixed time offset along its own trace (golden-ratio stratified over four
turns of the slowest level; each copy moves on with the body). A photon
can hit any copy; the contact uses that copy's real position, surface
velocity, spin and level-9 maze frame. This stands in for a denser field
(opacity × M) while every contact keeps the trace's geometry: where the
trace never goes (the polar hole, the corners of the envelope) nothing is
touched, at any M. Nothing takes photons in except a ball contact
(`Intake::Ball`, `CFM_D_INTAKE=ball`); there is no sponge and no neutron
rule. What a contact does is unchanged: the photon enters the maze (§15.9,
swept frame, the user's sign rules) and leaves by EjectSurface (§15.29),
escapes from the envelope at the exit latitude, trapped photons along the
pole over the measured 1/3 hole. Those two are still rules and are the
next things to question.

Build: `gpu_types::BALL_COPY_MAX` 64, copies appended to the ballkeys
buffer (`BALLKEY_COPY_*`); the move kernel loops copies only for photons
within reach of a body; knobs `CFM_C_COPIES` (report_intake),
`CFM_D_COPIES` (report_deuteron). Copies = 1 is the old ball: all 14 ball
and shell gates pass unchanged. Wall time does not change with M.

**Gate 1: lone bodies** (report_intake, Intake::Ball, swept maze, surface
emission, λ 0.3, n_a 8000, h 0.25, dt 0.06, R_D 6, 100 tu warm-up + 100
averaged, one seed). Raw: `reference/tc45/lone_*`.

| copies | proton contacts per entry | neutron contacts per entry | n / p intake |
|---|---|---|---|
| 1 | 0.030 | 0.029 | 0.98 |
| 4 | 0.092 | 0.091 | 0.99 |
| 16 | 0.277 | 0.277 | 1.02 |
| 64 | 0.308 | 0.309 | 1.03 |

- **The trace is porous and the knob drops out.** Opacity saturates by
  16 copies: even with 64, 69% of the charge entering the envelope
  crosses it without touching the trace. The free number M matters little
  above ~16 (c16 → c64: +11% contacts).
- **The proton recycles in Mathis's pattern with nothing imposed on
  intake:** net flow at r 1.5 is in at the poles (−111) and mid-latitudes
  (−96), out at the equator (+91) (×1e3 per step, c64). All maze exits
  are escapes, all equatorial.
- **The neutron takes in exactly what the proton does** (n/p 1.00 ± 0.03
  at every M). The 0.685 does not come out of the trace's intake (nor the
  0.81 of §15.5, which used other settings).
- **The neutron's difference is all in the maze:** every capture is
  trapped and leaves along a pole, 72% by one pole and 28% by the other,
  so a lone neutron self-propels hard (−204 per step along its axis at
  c64, against the proton's ~8). Net flow is out at the poles (+443), in
  at the mid-latitudes and equator: the reversed proton again, not
  Mathis's in-one-pole-out-the-other. The pole split presumably follows
  the 2:1 photon/antiphoton ambient through the maze's helicity choice
  (not checked).

**Pair screens** (64 copies, frozen, λ 0.3, h 0.25, dt 0.06, 150 tu
settle + 100 measured, self-force subtracted, one seed, 0 warnings). Raw:
`reference/tc45/tr_*`. Force toward the partner(s), per unit time.

| Screen | proton(s) | neutron |
|---|---|---|
| p-p pole to pole, centres 3 | +69 / +106 | |
| p-n pole to pole, centres 3 | −360 | +235 |
| p-n side by side, centres 3 | +145 | −92 |
| p-n-p on axis, centres 2.05 | −1045 / −2102 | net +420 along +z |

Lone self-forces (measured in the first run): proton (−107, −12, +23)
per unit time, neutron (−1, −7, **−2475**). The proton's −107 across
its axis should be zero by symmetry, so forces below ~100 are noise here.

- Every force is much weaker than with the sponge, as the porous trace
  implies; the p-p pull and the side-by-side deuteron are at the noise
  level.
- The one strong effect is the neutron's polar jets pushing protons off:
  on the deuteron's proton the neutron's photons give −265, and in the
  He3 both protons are pushed out, the one on the neutron's stronger pole
  twice as hard (−2102 against −1045), following the 72/28 pole split.
- So with the trace bodies the sponge is gone but the outcome is still
  set by a rule: what the neutron's maze does with a trapped photon
  (leave along the pole, placed on the envelope at c). Next screen:
  emission from the ball's own surface (MazeSpeed::EjectC) so the
  emitted charge must also get out through the trace
  (`reference/tc45/q_eject.sh`).

**Emission from the ball's own surface** (MazeSpeed::EjectC: at c
relative to the ball's surface, from the ball; 64 copies, otherwise as
gate 1). Raw: `reference/tc45/*_ejectc*`.

| | proton | neutron |
|---|---|---|
| contacts per entry | 0.509 | 0.440 (n/p **0.87**) |
| recaptured share of captures | 0.58 | 0.52 |
| emission bands polar/mid/equatorial | 0.13 / 0.28 / 0.59 | 0.13 / 0.48 / 0.39 |
| net flow at r 1.5, polar/mid/eq (×1e3/step) | **+10.7** / −3.2 / −0.6 | +30.9 / +24.1 / −26.3 |
| lone self-force per unit time | (+183, +389, −311) | (−33, −194, −2995) |

- Charge emitted inside the trace is mostly caught again by it (58% of
  the proton's captures are its own emission): the trace recycles
  internally, and intake per entry rises to 0.51.
- The neutron now takes in less than the proton (0.87), the first
  emergent n/p difference in intake on this body, but not 0.685.
- **The proton loses Mathis's pattern**: emission spreads off the disc
  and the net polar flow turns outward. The emergent poles-in /
  equator-out of gate 1 came from placing escapes on the envelope at
  their exit latitude, not from the trace. The ball moves near c, and
  its velocity rides on everything it emits.
- The deuteron on axis (frozen, 3 apart): proton −22, neutron −304,
  proton tilt torque 216; with lone self-forces of several hundred per
  unit time across the axis this screen is inside the noise.

Next, back on surface emission: the neutron's trapped photons leave by
the pole they were heading toward (`CFM_D_POLAR=through`, the user's
§15.32 rule), which should remove the 72/28 thrust; deuteron on axis and
He3 at contact (`reference/tc45/q_through.sh`).

**Through release on the trace bodies** (surface emission, 64 copies,
`CFM_D_POLAR=through`, frozen, λ 0.3, one seed, 0 warnings). Raw:
`reference/tc45/*_through.txt`.

| Screen | proton(s) | neutron |
|---|---|---|
| lone neutron self-force | | (−0.7, +0.3, **+5.6**): the thrust is gone |
| p-n pole to pole, centres 3 | −693 (neutron's photons −488) | −12 |
| p-n-p on axis, centres 2.05 | −1615 / −1553 | ~0 |

- Through release removes the neutron's self-propulsion (−2475 → +6)
  and makes the He3 symmetric, as expected.
- Both protons are still pushed off, because the trace proton absorbs
  the neutron's beam: `CFM_D_HOLE` only acts on envelope intake, and the
  trace's own polar clearing is narrower than the beam. The beam is
  spread over radius 1/3 (the hole measured from the swept trace, §15.29);
  the ball (radius 1/8) still reaches inside that radius, so the clear
  cylinder through the trace is narrower, roughly 1/3 − 1/8 ≈ 0.21 if
  1/3 is the ball centre's clearance (not measured).
- With the sponge plus a channel of the same width as the beam, the same
  He3 held (§15.44). With the trace, whether it holds turns on one
  geometric fact: does the neutron's beam fit the proton's clear hole.
  Both come from the same trace, so making them consistent (release
  spread = the trace's measured clear radius) is a geometry fix, not a
  tuned constant. User decision; not done.

### 15.46 The trace's clear polar hole, measured (2026-11-17)

`baryon_shells::tests::report_trace_clear_hole` (CPU, 2M samples, dt
0.0137) follows the level-9 ball along levels 9-12 and asks, for a line
parallel to the spin axis at offset rho: how often does the ball cover
it, and does a photon running down it at c through the body (z -1.2 to
1.2) touch the ball at least once.

- Ball centres never come closer than **0.347** to the axis (proton and
  neutron identical; the sign patterns change the direction of travel, not
  the swept geometry). That is the "measured trace hole 1/3" used since
  §15.29 for the trapped-release spread: it is the hole of the ball
  CENTRES.
- The ball has radius 1/8, so the cylinder no part of the trace touches
  is **0.222** (hard zero occupancy and zero touch chance for rho <= 0.22).
- Beyond it, one ball gives a touch chance per axial transit of 1-6%
  (proton) and 3-11% (neutron) for rho 0.24-0.46; with 64 copies that
  annulus is close to opaque. A beam spread uniformly over radius 1/3 puts
  1 - (0.222/0.333)^2 = **56%** of its photons in that annulus. That is
  the beam the trace protons absorbed in the §15.45 through-release
  screens.

So the 1/3 opening was a slip (centres instead of surface), not a choice.
The knob `RoughParams::polar_beam` (env `CFM_D_BEAM`, per body in
`GpuBody.lane.w`; default 1/3, so every earlier run is unchanged) sets the
opening. Overnight queue `reference/tc46/q_beam.sh` (same settings as the
§15.45 through screens): deuteron at 3 with beam 0.222 (also calibrates
the neutron's self-force), He3 at 2.05 with beam 0.222 on three seeds and
1/3 on the two new seeds (paired, to get under the ~100 noise), a 0.15
dose point, then a free He3 from contact (250 tu held, 600 free).

**Results (tc46 + tc47, frozen, inward force per unit time, end protons):**

| run | proton 0 | proton 2 |
|---|---|---|
| He3, beam 1/3, seeds 49344 / 777 / 31337 | −1615 / −1602 / −1596 | −1553 / −1542 / −1547 |
| He3, beam 0.222, same seeds | −1701 / −1681 / −1690 | −1638 / −1638 / −1636 |
| He3, beam 0.15, seed 49344 | −1715 | −1644 |
| He3, beam 0.222 + local pairing (§15.47), 49344 / 777 | −1747 / −1755 | −1695 / −1691 |
| deuteron at 3: beam 1/3 / 0.222 / 0.222 + local | −693 / −833 / −1116 | (neutron −12 / −16 / −37) |

- Seed-to-seed spread is only ~10-20, so differences of ~100 are real.
  (The "~100 noise" quoted in §15.45 was the lone proton's own axial
  self-force, a systematic that the screens subtract, not scatter.)
- Narrowing the beam makes the He3 push-apart slightly STRONGER, not
  weaker (1/3 → 0.222 → 0.15: −1605 → −1690 → −1715). The beam width is
  not what drives the protons off.
- By source (He3, beam 0.222, proton 0): from the neutron −927 via the
  facing pole and −154 via the far pole; ambient −759 facing / +374 far
  (similar counts, 2209 / 2190, so the ambient arriving from the neutron's
  side carries more momentum outward: it has been turned toward the proton
  by the neutron's emission); own emission −150. CORRECTION (2026-11-18):
  the lone trace neutron has NO maze-escaped emission (tc45
  lone_neutron_c64: esc-up/esc-down 0/0, every capture trapped, exit
  bands p/m/e 1.000/0/0), so "from n1" IS the polar beam. Of the 1616
  beam photons entering the proton's facing pole, 921 cross it (−450:
  slowed by collisions inside the envelope) and ~695 do not come out the
  far side (−477: captured). The trace leaves r < 0.222 clear, so the
  beam is being scattered by photon-photon collisions (in the 0.05 gap or
  in the proton's polar intake funnel, where ambient converges across the
  axis) before the proton's trace takes it. Next diagnostic: where the
  beam's photons first collide.
- Free He3 (beam 0.222, seed 49344): comes apart symmetrically; protons at
  4.8 from the neutron by t 180, run stopped at the domain limit.

### 15.47 Local (nearest-neighbour) photon pairing (2026-11-17)

User (2026-11-17): dense directed emission (discs, vortex walls, beam
tubes) acts on average as a semisolid wall that shadows what is behind or
inside it. The DSMC pairs collision candidates at random within a cell
(h 0.25 here), so a wall and the space it encloses (beam radius 0.222)
share cells and cannot shadow each other. `RoughParams::local_pairing`
(`CFM_D_LOCALPAIR=1`, maze_mode bit 13, default off) keeps NTC's
candidate count per cell but sorts the cell by a Morton order of 4x4x4
sub-cells and pairs each candidate with a neighbour 1-3 places away
(parallel rounds: masks 1-7, i.e. within Morton blocks of 8).

Checks: default-off gates 23/23 pass (tc47/gates_default.txt); the
collision rate is unchanged in the gas (ambient-ambient 12,758,757 local
vs 12,767,875 random, same seed, −0.07%). Effect: local pairing makes the
pushes stronger, not weaker (table above; deuteron −833 → −1116). Not
yet understood; the from-n1 split above comes first.

### 15.48 Beam fate and the p-n distance curve (2026-11-18)

Code (d8ae598): a tally that follows each photon the neutron releases
through a pole (the lone trace neutron emits nothing else, §15.46
correction). It records where that photon's FIRST collision happens
(inside the neutron's own envelope / inside another body / outside every
envelope) and the partner's emitter (ambient / the neutron itself /
another body). For first collisions inside another body it also records
the distance from that body's axis, and it records whether a photon a body
captures had collided first. Runs: trace bodies (64 copies, surface
emission, through release, beam 0.222, λ 0.3, random pairing), frozen,
coaxial, the proton's north pole and the neutron's south pole facing. The
He3 at 2.05 and a p-n sweep at centre distances 2.05-5 on seed 49344 ran
on ESTELLE; the same sweep on seed 777 ran on ISABELLE (reference/tc48).

**p-n force vs distance** (inward force; negative = pushed apart; mean of
2 seeds, seeds agree within 15):

| distance | 2.05 | 2.3 | 2.6 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| proton | −1757 | −1511 | −1204 | −828 | −290 | −127 |
| neutron | −65 | −45 | −25 | −15 | −15 | −8 |
| beam photons the proton captures (share of releases) | 0.33 | 0.30 | 0.25 | 0.19 | 0.10 | 0.05 |

The force pushes the bodies apart at every distance and falls
monotonically. It never changes sign and there is no standoff or well.
The proton's push falls about as d^-3 (d^-3.7 between 3 and 5), steeper
than a point source (d^-2) and nothing like a collimated beam (flat). The
neutron hardly feels the proton (the proton emits mostly into its disc).

**Beam fate.** No beam photon reaches either proton without colliding
first. Captures are 0.000 clean at every distance, the He3 included.

- In the deuteron the first collision is just OUTSIDE the neutron's
  envelope (no first collisions inside it). At d 3, 68% of first
  collisions are with the neutron's own emission and 30% with ambient. At
  d 2.05, 38% happen already inside the proton's envelope.
- The beam leaves exactly parallel (through release without the normal
  bit), so two fresh beam photons have zero relative velocity and cannot
  collide under the |v1−v2| kernel. The "own" partners are therefore beam
  photons that were already knocked sideways. The beam behaves as a
  collisional jet that spreads like a plume, which is why the push falls
  faster than d^-2. (CORRECTED 2026-11-18: an earlier version said each
  beam photon collides with its siblings 12-17 times, from n1-n1 pairs
  47-68 thousand per unit time against 7,900 releases. That count covers
  each photon's whole life, since a photon keeps its emitter tag until
  captured, mostly as diffuse gas around the neutron. Counted the same way
  it collides with ambient about 100 times. It says nothing about the
  beam itself; §15.49 counts the collisions near the exit directly.)
- He3 at 2.05 (both poles covered by protons): 73% of first collisions
  are inside a proton's envelope, 47% with siblings, 19% with ambient and
  7% with the proton's own emission. By distance from the proton's axis
  they are 0.04 / 0.12 / 0.19 / 0.25 / 0.13 in bins of 0.05 from 0 to
  0.25, and none beyond 0.25. So they all happen INSIDE the proton's
  clear polar hole (0.222), where the beam is crowded against the
  proton's own polar intake. 63% of beam photons end up captured by a
  proton, every one after a collision.
- Geometry: the beam opening (0.222) is the same as the clear polar hole
  (0.222, §15.46), so a coaxial beam is aimed straight DOWN the proton's
  hole. Unscattered, it would cross the proton without touching the trace
  balls. That is the through channel (Mathis: through charge runs pole to
  pole along a stack), and in this engine it can only be captured once
  something knocks it sideways.

Reading: in this engine the neutron's polar emission is a scattering
jet. Its push on a coaxial proton is a pressure from a plume, not a feed.
This repeats §15.46 at every distance: the proton is pushed away, never
pulled. Mechanics questions this raises (user decisions, nothing changed):

1. Should a photon that enters a proton's clear polar hole on an inbound
   course be taken into the proton's through channel (out of the gas and
   into the proton's pole-to-pole crossing), rather than free gas that
   collides inside the funnel?
2. Should a co-moving stream (a beam, a disc) be treated as the user's
   semisolid wall toward its OWN scattered members as well? Today one
   ambient hit inside the stream cascades into a dozen sibling collisions.
3. Is the beam truly parallel? A cone (normal bit, half-angle 12.8° for
   0.222) would spread it without any collisions.

### 15.49 Collisions near the neutron's pole (2026-11-18)

User question: is the engine making collisions where photons should pass
by, or is the beam far denser than pictured (a rough river, not a laser)?
Counter (`beam_near` in dsmc_collide.wgsl, TALLY_BEAM+27, 10 bins x 4):
every collision of a beam photon (from its release until its next
capture) while it is less than 1 outside its neutron's envelope and
within 45° of the axis. Bins are 0.1 in distance. Partners are ambient, a
FRESH beam photon (same neutron, not yet collided), any other photon of
the same neutron, or the other body. Frozen p-n, trace bodies, beam
0.222, λ 0.3; local pairing off on seed 49344 (ESTELLE), on with seed 777
(ISABELLE). Gates 23/23. reference/tc49; the first pass printed nothing
(a len == 27 check; outputs kept in old_noprint/, forces only).

Collisions per release within 1 of the pole:

| run | total | ambient | fresh beam | other own | proton's | proton push |
|---|---|---|---|---|---|---|
| d 3, random pairing | 14.3 | 7.0 | 0.67 | 6.1 | 0.59 | −833 |
| d 3, local pairing | 12.4 | 6.2 | 0.64 | 5.0 | 0.54 | −1126 |
| d 2.05, random | 12.1 | 5.6 | 0.63 | 5.1 | 0.84 | −1758 |
| d 2.05, local | 10.5 | 5.0 | 0.62 | 4.2 | 0.72 | −1825 |

(First pass, forces only, both seeds: local pairing −1122/−1123 at d 3 and
−1841/−1837 at 2.05; random −833/−822 and −1758/−1756.)

- Ambient collisions are what the mean free path predicts. In the first
  0.1 bin a beam photon meets ambient 0.36 times per release, against
  0.1/λ = 0.33 for a straight path. The engine is not inventing ambient
  hits.
- The beam is mostly gone within half a unit. Fresh-beam partners fall
  0.12 → 0.20 → 0.17 → 0.07 → 0.06 → 0.02 per 0.1 bin. Collisions between
  two fresh beam photons are rare (0.65 per release in all, since parallel
  photons need relative speed to collide).
- Around the pole sits a HALO of the neutron's own already-scattered
  photons, about as dense as the ambient (0.46 vs 0.36 in the first bin,
  0.73 vs 0.58 at 0.3-0.4). That halo is what the "own" share of first
  collisions in §15.48 was. The user's faucet picture fits: splash
  around the outlet.
- 14 collisions within 1 of the pole is not a dense beam. The field
  itself is thick: λ 0.3 is under a third of a body radius, so the 1-unit
  region is 3+ free paths deep. Scattered photons random-walk out of it
  (about (1/0.3)^2 ≈ 11 steps).
- Local pairing removes 14% of near-pole collisions (18% of the halo
  ones, 11% of ambient) and lets more beam reach the proton (captures
  0.192 → 0.220 at d 3). That is why the push grows 35% at d 3, but only
  4% at 2.05, where the beam is in the proton's funnel almost at once.
  Random pairing in 0.25 cells does add some spurious halo collisions,
  but it is not the main story.

Reading: the beam is a river through a thick medium, not a laser and not
an unusually dense stream. It stays coherent for only about 1-2 free
paths whatever the beam density, because the ambient alone forbids more.
At λ 0.3 that is 0.3-0.6, about the p-n gap at contact. So the axial
stream joining two nucleons (Mathis's binding) can only be a coherent
channel if the bodies sit within about one free path, or if the field
is thinner. λ is still a free parameter (no proton-scale density from
Mathis), and the denser fields where the H atom held (λ 0.1) make this
worse. A resolution check (λ 0.15, h halved; docs/VAST_PLAN.md A) would
separate grid effects from the physics.

### 15.50 Is the field too dense? λ sweep and grid check (2026-11-19)

User question (route A): does the beam scatter because the bodies must
sit this close to fuse, or because we have been running in a field far
too dense? Same frozen p-n setup as §15.48-15.49 (trace bodies, through
release, beam 0.222, random pairing, seed 49344). λ changes σ only: the
ambient count (n_a 8000) stays the same, so a larger λ is a thinner
field in collisions, not in photons. reference/tc50 (ESTELLE q50.sh; the
λ 0.15 runs on ISABELLE, h 0.15, dt 0.03, warm-up 300).

Proton push toward the neutron (negative = pushed apart):

| λ | h | d 2.05 | d 3 | d 4 |
|---|---|---|---|---|
| 0.15 | 0.15 | −1900 | −742 | |
| 0.3 | 0.25 | −1758 | −833 | −287 |
| 0.3 | 0.125 | −1955 | −1065 | |
| 0.3 | 0.25, local pairing | −1825 | −1126 | |
| 0.6 | 0.25 | −1444 | −943 | −408 |
| 1.0 | 0.25 | −1071 | −915 | −491 |

Beam reaching the proton (share of neutron releases captured by it; a
CLEAN capture, with no collision first, is 0.000 in every run):

| λ (h) | d 2.05 | d 3 | near-pole collisions per release, d 3: total / fresh beam |
|---|---|---|---|
| 0.15 (0.15) | 0.41 | 0.27 | 36.9 / 0.71 |
| 0.3 (0.25) | 0.33 | 0.19 | 14.3 / 0.67 |
| 0.3 (0.125) | 0.34 | 0.22 | 13.2 / 0.67 |
| 0.6 (0.25) | 0.25 | 0.15 | 5.2 / 0.44 |
| 1.0 (0.25) | 0.18 | 0.13 | 2.5 / 0.27 |

- **The repulsion is not a dense-field artefact.** A field with 7x fewer
  collisions (λ 0.15 → 1.0) still pushes the pair apart at every
  distance. At d 3 the push hardly moves (−742 to −943). At d 4 it GROWS
  as the field thins (−287 → −491): the beam's momentum carries farther
  before it spreads. Only at contact (2.05) does a thinner field push
  less.
- **Why: momentum conservation.** The neutron sends its beam toward the
  proton. Collisions only pass that momentum around. Some reaches the
  proton in the neutron's own photons ("from n1": −758 at λ 0.15, −486
  at λ 1.0, d 3). The rest is handed to ambient photons, which then
  strike the proton's facing side: the ambient difference is about 0 at
  λ 0.15 and −400 at λ 1.0. The two shares trade off, and the total stays
  near −750 to −950. Collisions can spread outward momentum, but never
  turn it around. A thick field spends it near the neutron; a thin field
  carries it farther.
- **The proton is a stopper, not a pipe.** Even at λ 1.0, no beam photon
  is captured clean. At d 3, 8% of releases first collide INSIDE the
  proton (in its clear hole): the beam enters the through channel and is
  then captured or scattered there, and its momentum stays in the
  proton. Mathis binds fused nucleons with a shared through-stream and
  outside charge pressure (grav4). A stream that passes through the
  proton and out of its far pole would hand on its momentum instead of
  depositing it. What the proton does with axial photons in its hole is
  a mechanics decision (§15.48 question 1), not a density setting.
- **Near-pole collisions scale with 1/λ.** Collisions × λ is 2.5-5.5 in
  every run, so §15.49's count belongs to the medium. Fresh-beam hits
  stay under 1 per release.
- **Grid check.** At λ 0.3, halving h (0.25 → 0.125) raises the push 28%
  at d 3 and 11% at 2.05. The two seeds agree within 15, so this is a
  resolution effect: 0.25 cells smear the beam's momentum sideways.
  Local pairing in 0.25 cells gives nearly the fine-grid answer (−1126
  vs −1065 at d 3, −1825 vs −1955 at 2.05). So local pairing is a cheap
  stand-in for halving h. Signs and trends hold at every resolution;
  magnitudes at h 0.25 random pairing are 10-30% low.
- Gravity plays no part here: inside R_D 6 it is about 1e-17 of the
  charge push (quantumg.html, see the gravity note under §15.43).

Default candidates (user decides): local pairing on, which recovers
most of the h λ/2 result at no extra cost; λ 0.3 for screens, since the
sign and trend do not depend on λ. λ is still free: no Mathis density
at proton scale. The sweep says it matters less than the absorbing
proton does.

### 15.51 Pipe test: let axial photons run through the proton (2026-11-19)

Asked by the user after §15.50 ("try it, we'll go over it at lunch"). A
TEST switch, not a mechanics change: `RoughParams::pipe_classes /
pipe_cos / pipe_mouth` (env CFM_D_PIPE=p|n|pn, CFM_D_PIPE_DEG,
CFM_D_PIPE_MOUTH), ballkeys row 49 (BALLKEY_STRIDE 49 → 50). A photon
entering a pipe body's envelope within the mouth (0.222 of the radius:
the trace's own clear hole, report_trace_clear_hole) and heading inward
within the pipe angle of the axis is turned exactly onto the axis. It
then runs down the ball-free hole and out the far pole unless a photon
collision knocks it into the walls. The body takes only the sideways
momentum of the turn, booked to the photon's source. Counted in
TALLY_HOLE_PASS ("pipe:" line). Off by default; gates 23/23. Frozen p-n,
λ 0.3, h 0.25, seed 49344, as tc48 (reference/tc51; ISABELLE: 90° and
20° + local pairing).

| setting | photons piped /tu (d 3 / 2.05) | push d 3 | push d 2.05 | push d 4 |
|---|---|---|---|---|
| none (tc48) | – | −833 | −1758 | −287 |
| proton, 20° | 419 / 3268 | −807 | −1745 | −272 |
| proton + neutron, 20° | 418 / 3260 (n 19) | −805 | −1733 | |
| proton, 45° | 1022 / 3906 | −788 | −1713 | |
| proton, 90° (whole mouth) | 1457 / 4429 | −794 | −1707 | |
| none, local pairing (tc49) | – | −1126 | −1825 | |
| proton, 20°, local pairing | 772 / 3640 | −1094 | −1818 | |

- **The pipe changes the push by 2-5%** (seed spread ~1-2%). The proton's
  capture of neutron beam photons does not move (0.192 → 0.192-0.199
  at d 3), and clean capture stays 0.
- Why: the mouth is too small for what arrives. The clear hole is 0.222
  of the radius, about 5% of the proton's face. By the time the beam
  crosses the gap it is a splash (§15.49: mostly gone within 0.5), so
  most of the neutron's photons strike the face outside the hole and are
  captured there. Piping the whole mouth at any angle takes only ~100 off
  the direct "from n1" push (−516 → −418 at d 3, 90°). The ambient
  difference then grows by about as much: the momentum still gets
  through, handed to ambient instead.
- The neutron's own mouth pipes almost nothing (19/tu): its pole is
  busy emitting its beam outward.
- One side observation: in every pair run the proton's FAR pole gets
  10-13% fewer ambient photons than when it is alone (2533 vs 2908 at d 3,
  20°). That deficit (−160 to −180) is a third of the push. Something
  exiting the proton's far side (its own polar release, plus what passes
  through) shields that pole from ambient (the user's "emission walls"
  picture), and the back pressure that would push it toward the neutron
  goes missing. Not yet measured directly.

- At d 2.05 the gap is only 0.05, so the drain IS under the tap: 3300-4400
  photons/tu are piped. The push still barely moves. The hole itself is
  the trouble: it is 2 long (pole to pole), about 7 free paths at λ 0.3,
  and the gas inside the envelope is as collisional as outside. A piped
  photon collides inside the proton (first collisions "inside another
  body": 0.10 ambient + 0.25 the neutron's own halo, §15.48) and the
  scattered photon then hits the walls and is captured.

Reading: in this engine a through-stream cannot bind the pair. Far from
contact, no coherent stream reaches the proton; at contact, none can
cross it. In both cases the cause is the same thick, random gas that
§15.49-15.50 measured. Mathis's locked axial stream needs the channel
to stay coherent over a body length (2 radii). That means one of these:
(a) a field whose free path is at least a body length, at least along
the axis. §15.50's λ 1.0 is half that and still repels, but it did not
have the pipe;
(b) photons inside a body's hole that do not collide with the gas
there: the channel as a protected lane (the earlier recycling.rs
through-lane worked that way);
(c) the two bodies' polar flows organising the gas around the axis into
one channel. No mechanism for that yet.
Candidate next screens (user decides): pipe + λ 1.0; pipe + no
photon-photon collisions inside a pipe body's hole (b); and a direct
measure of the far-pole ambient deficit.

### 15.52 Protected lane, helix swirl, λ 1.0 pipe, far-pole partners (2026-11-19)

Code (test knobs, no Mathis values, all off by default):
- `CFM_D_PIPE_LANE=1` (`RoughParams::pipe_lane`): a piped photon carries
  FLAG_LANE (bit 25) and `try_pair` skips any pair that holds one. It
  collides with nothing until it leaves the envelope or is captured (both
  clear the flag).
- `CFM_D_PIPE_SWIRL=deg` (`pipe_swirl`): at the mouth, the piped direction
  is tilted by that angle around the axis in the sense of the body's outer
  spin (`signs[3]*speeds[3]`). Inside the body the velocity is then
  rotated about the axis each step by v_az·dt/ρ, so the photon follows a
  helix until its first collision. That turning momentum goes to the
  body's SH_DP/SH_TORQUE. A photon entering from the other pole gets the
  same azimuthal sense with the opposite axial sign, which gives the
  opposite-handed spiral the user described. Ballkey row 49 .w carries
  the signed swirl; BALLKEY_STRIDE is now 50.
- Far-pole collision tally (TALLY_FAR, 24 slots, `far_tally` in
  dsmc_collide). It counts collisions within s<1 outside body 0's
  envelope and within 45° of its axis, split by pole, by s<0.5, and by
  partner pair: a = ambient, o = body 0's own photon, x = another body's.
  It prints for the lone calibration and for the pair.

Runs: reference/tc52. ESTELLE ran q52.sh; ISABELLE ran q52_*. All at h
0.25, n_a 8000, seed 49344, ball intake, polar through-beam 0.222. Push
is on the proton, toward the neutron; negative means apart.

| setting | λ | d 3 | d 2.05 |
|---|---|---|---|
| no pipe (§15.50, rerun q52_pn_3_base) | 0.3 | −813 | −1758 |
| pipe 20° (§15.51) | 0.3 | −807 | −1745 |
| pipe 90° (§15.51) | 0.3 | −794 | −1707 |
| **pipe 20° + lane** | 0.3 | **−665** | **−330** |
| **pipe 90° + lane** | 0.3 | **−393** | **+70** |
| **p and n pipe 90° + lane** | 0.3 | – | **p +55, n +43** |
| pipe 20° + swirl 45° | 0.3 | −840 | −2020 |
| pipe 20° + swirl 45° + lane | 0.3 | −826 | −1826 |
| pipe 20° + swirl 70° | 0.3 | −857 | – |
| no pipe (§15.50) | 1.0 | −915 | −1071 |
| pipe 20° | 1.0 | −857 | −1066 |

Pipe counts (photons turned per unit time) at d 2.05:
- lane20: 3102
- lane90: 3998 (with the neutron also piped: p 4179, n 481)

At d 3 the 20° pipe turns about 400 per unit time and the 90° pipe about
1200.

Findings:
1. **The lane is the whole effect.** At contact, the same 90° pipe with
   collisions allowed gives −1707. With the hole protected it gives +70.
   The "from n1, N entry" push on the proton goes from −525 to +82, and
   proton captures fall from 8295 to 7320. When nothing scatters the
   neutron's beam inside the hole, the proton passes it through instead
   of absorbing it.
   - With both bodies laned, both are pulled together: p +55, n +43. This
     is the first attractive p-n screen in the GPU engine.
   - It is small: about 4% of the no-lane push.
   - It is a single seed. §15.48 put two seeds within about 15 of each
     other.
   - It holds only at contact. At d 3 the lane still repels (−393), so the
     sign changes somewhere between 2.05 and 3. The profile would be a
     shallow well at contact behind a repulsive barrier, not a long-range
     pull.
   - Caveats: the lane is a rule, not a mechanism. nuc2.pdf says photons
     in the pole channel "suffer a lot of edge hits". The 90° funnel
     straightens everything that enters the mouth. Both are scaffolding of
     the kind feedback_emergent_intake_goal allows only as a probe.
2. **The helix as built is invalid.**
   - The guidance rotates the velocity and then moves the photon in a
     straight line. Each step that drifts the radius outward,
     ρ² → ρ² + (v_az·dt)². Over a 2-long hole at 45° (about 48 steps)
     that adds about 0.085 to ρ², so ρ reaches about 0.3. The hole radius
     is 0.222, so helix photons spiral out into the balls.
   - Evidence: with lane + swirl, 0.101 of beam releases are captured
     clean by the proton; every other run shows 0.000. Swirl also undoes
     the lane (−330 becomes −1826) and makes the plain pipe worse at
     contact (−2020).
   - So these numbers say nothing about the user's idea. A fair test needs
     the helix held at its entry radius: a rigid circular step, or a
     radial re-projection after each move.
   - Even then, the grid cell (0.25) is wider than the hole (0.222).
     DSMC pairs within a cell, so two interleaved helices cannot be told
     apart. What it can see is the lower relative speed of co-rotating
     opposite streams (g = 2cosα).
3. **The pipe at λ 1.0 does nothing:** −857 vs −915 at d 3, and −1066 vs
   −1071 at contact. Even with the hole 2 free paths long, collisions in
   the hole decide the outcome. Only the full lane changes it.
4. **What starves the proton's far pole (λ 0.3, d 3).**
   - Alone, the S-pole region has 68860 collisions per unit time, of
     which 50435 are a-a and 16957 a-o.
   - In the pair it has 69964: a-a 46085, a-o 16559, a-x 4763, o-x 890.
   - The total barely changes, but the neutron's scattered photons have
     wrapped round to the proton's back. They do about 8% of the
     collisions there, in place of ambient-ambient hits.
   - Ambient arrivals at the far pole fall 13%, versus 3% at the
     neutron's far pole (the share of global depletion when two bodies
     convert ambient). So about 10 points is this local halo.
   - At λ 1.0 the deficit is larger (−185 to −283) while a-x at the S
     pole is only 1485. In a thin field, the deficit there comes from
     farther out.
   - The lane runs cut the far-pole deficit too: −112 at lane90, d 3.

Mathis (search_mathis):
- halbach.pdf: a photon and an antiphoton meeting head-on spin each other
  up and attract, and he calls it "what happens along the nuclear pole".
  Same-spin pairs spin down and repel.
- voyag.pdf: photons hit edge to edge, not head-on.
- rhrule.pdf: protons act as fans herding photons through the channels.
  This supports a co-rotating swirl.
- per4.pdf: opposed streams cancel linearly while their spins stack.

Together these say the channel is collisional, but in a specific way: its
hits are spin exchanges, not the isotropic momentum scattering DSMC does.
The lane result is consistent with that. What breaks the stream in this
engine is momentum-randomising collisions in the hole, and Mathis's
channel collisions do not randomise momentum.

Candidate next screens (user decides):
- Lane distance sweep (2.05, 2.2, 2.5) to find the barrier and the depth
  of the well.
- A second seed at d 2.05.
- A radius-held helix.
- A spin-exchange collision rule for photons in a hole: opposed axial
  photons swap or stack spin and keep their linear momentum, in place of
  the lane. This is the mechanism version of the lane knob.

### 15.53 Lane distance sweep and a channel spin-exchange rule (2026-11-19)

The user picked the three candidates in order: lane sweep plus a second
seed, then the spin-exchange rule ("a vital piece we might have been
missing"), then a radius-held helix.

**1. Lane sweep (p and n both piped 90° + lane, λ 0.3).** Runs:
reference/tc53. ESTELLE ran q53.sh (2.2 calibrates; 2.5 and 2.75 reuse its
FSELF). ISABELLE ran q53_pn_* (each one calibrates itself). Force is
toward the other body, so positive means attraction.

| d | proton | neutron |
|---|---|---|
| 2.05, seed 49344 (§15.52) | +55 | +43 |
| 2.05, seed 7177 | +61 | +36 |
| 2.2 | −2 | +7 |
| 2.35 | −159 | −42 |
| 2.5 | −282 | −26 |
| 2.75 | −420 | −25 |
| 3 | −410 | −15 |

- **The second seed reproduces the attraction at contact.** The two seeds
  are within 7.
- **The well is very narrow.** The sign changes near 2.2, which is 0.15
  radii from contact. Beyond that the push on the proton grows until 2.75
  and then levels off at about −415.
- **Overall the pair is still repelled.** The well is about 60 deep; the
  repulsion outside it is about 415. A free pair released at 3 would
  separate. It would only stay together if it were already in contact.
- Almost all of the repulsion acts on the proton. The neutron is only
  weakly repelled (−15 to −42), and is even pulled slightly at 2.2.

**2. Channel spin-exchange rule (mechanism candidate for the lane).**

What Mathis says (search_mathis):
- halbach.pdf: a photon and an antiphoton meeting head-on spin each other
  up and attract, and he calls this "what happens along the nuclear pole".
- Same-spin photons meeting head-on spin each other down and repel; their
  spin energy becomes linear energy.
- Total energy is conserved, but spin energy alone is not.
- Photons travelling side by side do almost nothing.
- A reversed photon is an antiphoton, so in lab terms "opposite spins
  head-on" means parallel lab axial spins (b.w_a·b.w_b < 0 for a head-on
  pair).

Code (test knobs, all off by default; `RoughParams::pipe_spin`,
`pipe_spin_eta`):
- `CFM_D_PIPE_SPIN=1` with `CFM_D_PIPE_ETA=η` turns it on. It sets
  maze_mode bit 14, with η·255 in bits 16..23. It is ignored when the
  lane is on.
- Any pair that holds a FLAG_PIPED photon goes to `chan_collide` in
  dsmc_collide.wgsl instead of the normal rough-sphere collision. Channel
  events do not count as collisions.
- **Co-moving pairs** (dot(dir_a, dir_b) ≥ 0): nothing happens.
- **Head-on with parallel lab spins** ("pass", spin-up): the pair keeps
  passing. η of the relative linear energy ¼|u|² goes into the two outer
  spins, half each, along their current spin axes. u shrinks by √(1−η).
- **Head-on with antiparallel lab spins** ("bounce", spin-down): the pair
  bounces, so u becomes −u. η of the outer spin energy goes into |u|².
- In both cases the centre-of-mass velocity is untouched, so momentum is
  exact, and total energy is exact.
- The new tally TALLY_CHAN (3080, 4 per body) counts pass, bounce and
  co-moving events, plus the energy moved to spin. It prints as
  "channel:" lines.

Results (both bodies piped 90°, λ 0.3; proton / neutron push toward each
other):

| rule | d 2.05 | d 3 |
|---|---|---|
| pipe 90°, no lane (§15.52) | −1707 (p only) | −794 (p only) |
| lane (above) | +55 / +43 | −410 / −15 |
| spin rule η 0 | −400 / +23 | −555 / −25 |
| spin rule η 0.3 | −601 / +15 | −612 / +2 |

Channel events per unit time on the proton at d 2.05:

| η | pass | bounce | co-moving | energy to spin |
|---|---|---|---|---|
| 0 | 10687 | 7117 | 11479 | 0 |
| 0.3 | 14903 | 11594 | 28034 | +1235 |

The neutron has about 900 pass, 700 bounce and 750 co-moving events.

- **The spin rule recovers about 75% of the lane's effect at contact**
  (−1707 to −400), but it does not turn the push into a pull. The proton
  is still repelled. The neutron is pulled slightly, +23 at contact and
  +15 at η 0.3.
- **Bounces are the difference from the lane.** About 40% of head-on
  events are bounces. A bounce sends the piped photon from the neutron's
  beam back out of the hole toward the neutron, and the proton's outgoing
  photon back into the proton. That reflects the beam's momentum off the
  proton face instead of passing it through. At η 0 a pass is exactly the
  lane, so all of the lost attraction comes from the bounces.
- **η 0.3 makes it worse at both distances.** Pass events outnumber
  bounces, so net linear energy turns into spin (+1235 per unit time).
  Photons slow down in the hole, more of them stay in it longer (co-moving
  events go up from 11k to 28k), and proton captures rise from about 7500
  to 8100. Slower piped photons are captured instead of passed.
- **Open reading of "attract".** Energy conservation forces a spin-up to
  take linear energy, so it slows the closing pair. That is the opposite
  of attraction in the sense of speeding up. "Attract" might instead mean
  "the pair stays together and passes on", which is what η 0 does. That is
  a mechanics decision for the user.
- The spin direction of the incoming stream decides the pass/bounce
  split. The neutron's beam meets the proton's own polar outflow, and with
  this pole pairing about 60% of head-on events are spin-up. A pairing
  with more spin-up events would come closer to the lane result.

**3. Next: the helix radius from a real photon trace (user, 2026-11-19).**
- The user's helix is not an ideal helix. It is the linear trace of a
  photon with at least 4 stacked spin levels, which approximates one.
  Its radius is set by the spin levels.
- Plan: find the spin levels whose trace radius is just below the pole
  channel (hole radius 0.222 in proton radii). Use that photon flavour
  for piped photons. Its stored spin energies (levels and speeds) would
  then set the exchange amounts in the channel rule, instead of the η
  knob.
- The guidance needs a radius-held step (rigid circular step or radial
  re-projection), so it does not leak out as in §15.52.

### 15.54 Trace-radius helix and quantum spin exchange (2026-11-19)

**User decision (2026-11-19).**
- c is the observed average speed of detectable photons, not a hard limit
  (charge3.html: "The speed of light may be an average"). So a head-on
  spin-up spends a share of linear speed.
- That share should come from the stacked-spin energies of the piped
  photon's flavour, not from the free η knob.
- The user's framing of attraction: nothing is pulled. Apparent attraction
  is a damping of matter's push, and the outside field pushes in on the
  sides a neighbour's emission does not cancel. Removing repulsion is
  progress. Our pair screens (pair minus lone self-force) already include
  that outside push.

**1. Trace reach of real spin stacks.**
`spin_stack::report_trace_reach` (ignored test) samples the lab-frame
trace of a stack and reports its reach in proton radii (the proton is
level 12, amplitude 512).

| stack | sum of orbit radii | sampled max reach |
|---|---|---|
| levels 1-4 | 0.0137 | 0.0112 |
| levels 1-8 | 0.123 | 0.097 |
| levels 1-10 | 0.248 | 0.192 |
| levels 1-11 | 0.498 | 0.43 |

- The hole radius is 0.222. Levels 1-10 fit it best (reach 0.19), but
  level 10 is a meson / moving-electron stack, and bohr3.pdf says the hole
  admits photons, not electrons.
- Levels 1-8 is the largest photon-tier flavour. We use the outer orbit
  radius of the top orbital level as the helix radius: 0.0625 for level 8,
  0.125 for level 10.

**2. Radius-held helix (test knob `CFM_D_PIPE_HELIX=L`).**
- Ballkey row 50 holds the helix radius r_h. For a piped photon in the
  hole, the move step turns the velocity about the body axis by
  φ = sign(helicity)·|v_perp|·dt / (r_h·R). That is a circular step at
  fixed radius, so the photon no longer drifts out of the hole as in
  §15.52. Clean captures inside the hole fall to 0.001.
- Every turn is charged to the body (TALLY_SH_DP / TORQUE), the "fan"
  reading of rhrule.pdf. An uncharged version gave the same axial result.
- The tilt at the mouth (`CFM_D_PIPE_SWIRL`, 45° here) gives the helix its
  sideways speed. That speed comes out of axial speed.

**3. Quantum spin exchange (test knob `CFM_D_PIPE_QUANTUM=1`, with
`CFM_D_PIPE_SPIN=1`).**
- photon5.pdf: energy transfer is quantized, "one particle loses a spin
  and one gains". limat.pdf: head-on pairs spin each other up into the next
  level, or cancel and are stripped.
- A pass spends one engine quantum per photon (2 × ½κ·edge0², κ 0.4) from
  the pair's relative linear energy, if there is enough. Otherwise
  nothing changes.
- A bounce strips one stacked level from each photon and returns its
  energy to linear motion. A base photon (k = 0) keeps its own axial spin.
  The first build also stripped k = 0, which zeroed the helicity, so every
  later event counted as a bounce. That is fixed.
- The amounts are the engine's stacking quantum, not Mathis's tier-energy
  table. The table's level energies are far larger than one photon's
  linear energy in natural units, so a single collision cannot pay them.
  This is stated as a limit of the scale model.

**Results (calibrated, FSELF subtracted, λ 0.3, h 0.25, both bodies piped
90°; proton / neutron push toward each other):**

| rule | d 2.05 | d 3 |
|---|---|---|
| lane, straight (§15.53) | +61 / +36 | −410 / −15 |
| spin rule η 0 (§15.53) | −400 / +23 | −555 / −25 |
| spin rule, quantum | −768 / +15 | −650 / −6 |
| lane + helix level 8, 45° | −1089 / −15 | |
| lane + helix level 10, 45° | −1084 / +6 | |
| helix level 8 + spin rule η 0 | −1773 / +74 | |

On the proton with the quantum rule at d 2.05, there are 14.0k passes,
11.4k bounces and 30.3k co-moving events per unit time. Energy to spin is
+937 and captures are 8433, up from about 7500 for η 0.

- **Slowing the axial transit makes the push more repulsive, every time.**
  Spending speed on spin-up (η 0.3 in §15.53, the quantum rule here) and
  tilting into a helix both slow the piped photons along the axis. The
  proton then captures them instead of passing them through, and the
  captured beam momentum is pushed onto the proton face.
- **The helix radius does not matter.** Level 8 and level 10 give the same
  result to within noise (−1089 and −1084). The cost is all in the mouth
  tilt. The helix is contained, but a 45° tilt cuts axial speed by 29%.
- **Helix and spin rule together are the worst case** (−1773). The
  helix keeps photons in the hole longer, which more than doubles channel
  events (28k passes, 26k bounces), and bounces reflect the beam.
- **At h 0.25, an internal-trace helix is the same as the straight pipe.**
  Read as the photon's own trace (no change in its center-of-mass path),
  the level-8 helix radius (0.0625 R) is a quarter of a cell. DSMC
  pairs and moves photons by center of mass, so the model cannot tell
  that helix from the straight lane.

**Next options.**
- **High resolution.** Cells smaller than the hole (h ≤ 0.05) would let an
  internal-trace helix change who collides with whom. That needs the
  rented-GPU plan (VAST_PLAN): the cell count grows as 1/h³, and the
  photons per cell must stay high enough for pairing.
- **Untilted helix.** Keep the full speed c on the axis and carry the
  helix only as the trace (spin), not as a center-of-mass tilt. This is
  the lane result with spin state attached. It tests whether helicity
  matching in the hole (pass versus bounce) can do better than the plain
  lane at contact.
- **Pole pairing.** About 55% of head-on events are spin-up with this
  pairing. Antiparallel pole pairings, or a neutron beam with mixed
  helicity, would change the split.

### 15.55 Edge-on passing in the hole: no bounce (2026-11-19)

**User framing (2026-11-19).** The helix was a thought experiment about
two opposed flows swirling down one drain from both ends and passing each
other. If both flows are funnelled into the same pipe, they should often
meet side by side, in the edge-on spin-transfer position, not head-on.
Wave-tracing them down the channel, and rechecking whether an electron can
be held on without falling in, wait for the high-resolution rented runs.

**Rule (test knob `CFM_D_PIPE_EDGE`, with `CFM_D_PIPE_SPIN=1`; maze_mode
bits 24..25).**
- An edge-on contact does not reverse axial motion, so in `chan_collide` a
  head-on pair of opposed flows always passes. Only spin is exchanged.
- `EDGE=1`: the §15.53 split is kept (parallel lab spins spin up). A
  spin-down no longer bounces; its freed spin energy goes to linear speed
  along each photon's own direction. Momentum and energy stay exact.
- `EDGE=2`: the same, with the split reversed. This is the gear reading:
  for two bodies side by side spinning about the travel axis, parallel
  spins move their surfaces opposite ways at the contact and grind (spin
  down), while antiparallel spins mesh (spin up). halbach.pdf's head-on
  wording and the gear picture disagree, so both are run.
- With η 0 and no quantum, `EDGE=1` changes no velocities, so it is the
  §15.52 lane by construction and is not run again.

**Results (calibrated, λ 0.3, h 0.25, both bodies piped 90°; proton /
neutron push toward each other; proton captures per unit time at
d 2.05):**

| rule | d 2.05 | d 3 | captures |
|---|---|---|---|
| lane (= edge, η 0) (§15.53) | +61 / +36 | −410 / −15 | ~7400 |
| bounce, η 0 (§15.53) | −400 / +23 | −555 / −25 | ~7500 |
| bounce, η 0.3 (§15.53) | −601 / +15 | −612 / +2 | ~8100 |
| bounce, quantum (§15.54) | −768 / +15 | −650 / −6 | 8433 |
| **edge, η 0.3** | **−237 / +19** | | 7869 |
| edge, quantum, gear split | −374 / +29 | −496 / −31 | 8004 |
| edge, quantum | −477 / +24 | −564 / −15 | 8218 |

Channel events on the proton at d 2.05 (spin-up, spin-down, co-moving):
edge η 0.3 15.6k / 12.4k / 30.9k; edge quantum 13.0k / 10.2k / 30.4k;
gear split 8.3k / 12.7k / 24.9k.

- **Removing the bounce helps at every setting.** With the same energy
  rule, edge-on passing cuts the contact push from −601 to −237 (η 0.3)
  and from −768 to −477 (quantum). At η 0.3 it recovers about 85% of the
  no-lane push (−1707) while still spending linear speed on spin, as the
  user's c-is-average decision asks.
- **The push tracks proton captures.** Across all seven rules the contact
  push gets worse as the proton captures more of the beam (lane ~7400,
  edge η 0.3 7869, gear 8004, quantum 8218, bounce quantum 8433). Anything
  that slows or turns back piped photons in the hole lets the proton
  absorb them.
- **The quantum exchange costs more than η 0.3,** even though it moves
  less energy into spin (+759 against +1093). Each quantum event is a
  large step for a slow photon, so a few photons stall and are captured.
  The proportional rule slows all of them a little.
- **The gear split beats the head-on split** (−374 against −477). It turns
  more events into spin-downs (12.7k against 10.2k), and in edge mode a
  spin-down speeds the photons up.
- At d 3 every channel rule stays near −500 to −600, against −410 for the
  lane. The well still lives only near contact.
- None of the rules beats the lane. Any spin exchange that takes linear
  energy costs some attraction at h 0.25. Whether the spin it builds pays
  back (for example by changing what the proton emits) cannot show up
  until the trace is resolved (high-resolution runs).

### 15.56 Overnight tc56: high-res lane, free He3, tilt, three-body screens, electron, bubble maps (2026-11-20)

Standard config (§15.55) unless noted. ESTELLE ran reference/tc56/q56e.sh. ISABELLE ran
q56_a..f. Results are in reference/tc56. Frozen numbers are pair minus lone self-force, toward the
partner.

| run | setup | result |
|---|---|---|
| hi-res lane | p-n 2.05, n_a 16000, h 0.125 (14.5M photons) | p **+219**, n +14 (h 0.25: +61/+36, +50/+35) |
| hi-res edge η 0.3 | same, PIPE_EDGE 1, η 0.3 | p −336, n +10 (h 0.25: −237) |
| map, no lane | p-n 2.05 | p −1758, n −68 |
| map, lane | p-n 2.05 | p +50, n +35 |
| map, d 4 | p-n 4, no lane | p −287, n −15 |
| p-n-p frozen | 2.05, no lane | outer p −1697 / −1630, n ≈0 |
| p-n-p frozen + lane | 2.05 | outer p **+41 / +57** |
| n-p-n frozen | 2.05, no lane | outer n −52 / −55 |
| n-p-n frozen + lane | 2.05 | outer n **+411 / +394** |
| tilt 10° + lane | p-n 2.05, positions held, axes free | p **−825**, axis stays at ~10° and slowly precesses |
| free He3 + lane | p-n-p 2.05, free move + rotate | holds ~100 tu, then the lower proton runs out, the top one follows; apart by t 366 |
| free e, polar start | e at 2.5 on the p pole | falls in to contact (1.2) at ~63° from the pole and stays pressed there (+40) for 500 tu |
| free e, side start | e at 2.5 on the equator | pushed out to 4.8; the run stopped at t 126 |

Findings:
- **Resolution raises the lane, it does not erase it.** Halving h (at 2x photons, same λ) turns
  the lane proton +61 into +219. The edge rule moves the other way (−237 → −336). So the lane is
  not an h 0.25 artefact. The buffer split for higher resolution is worth doing.
- **The lane carries to three bodies.** Both p-n-p and n-p-n turn attractive at contact with the
  lane. n-p-n is the strongest result so far (+400 on each neutron). Without the lane p-n-p is
  the usual −1700 and n-p-n only −50.
- **Free He3 still comes apart.** The frozen well is small (+41/+57) and only ~0.15 wide (§15.53).
  With no damping, a drift of 0.03 in gap plus 0.04 of lateral slip moves the mouths off line and
  the push runs away. The lower proton goes first.
- **Tilt kills the lane.** 10° of proton tilt takes it from +61 to −825, with a sideways push
  (+394 in x) and a torque of ~230. The gyroscopic spin (L_spin 8.75e5) turns that torque into a
  slow precession (axis y 0.01 → 0.08 in 290 tu), not a swing back into line. The windsock
  righting is not seen at this spin; it would need either a smaller L_spin or a dissipation of the
  precession.
- **Electron is not held off.** From the pole it falls to contact at mid-latitude and stays
  pressed on. From the equator the disc emission blows it away. Nothing settles at a distance.
- **Bubble maps (CFM_D_MAP works).** With the lane, the pair becomes one through-pipe: dense jets
  leave both outer poles (density ~4x ambient at z ±2, |vz| 0.8). Without the lane, the proton's
  outer jet is gone and the neutron's stream ends at the proton. At d 4 only the neutron's outer
  jet is strong. The side probes (R 1.5-4) are the same in all three runs (density 0.95-0.98, a
  slight inflow). The "acting as one" shows along the axis, not as a reinforced equatorial wall,
  at this resolution.

### 15.57 First rented queue (Vast RTX 5090): free triples with the lane, tilt without gyroscope (2026-11-21)

scripts/vast/q57.sh on one RTX 5090 (4 jobs at once, all 8 done in 1 h 34 min, $0.52/h). Same
config as §15.56. Results in reference/tc57. The box reports the same 2 GiB storage-binding
limit as ours (max_buffer_size 4 GiB), so the 19M-photon cap stands. The gpu::dsmc gates pass
one per process; in one process the later GpuContext::new calls fail in this container.

| run | outcome |
|---|---|
| free n-p-n + lane, seeds 49344 / 1 / 2 | all come apart: the middle proton slides out sideways from t ~150; it leaves by t ~350 |
| free n-p-n + lane, hi-res | the same, faster (out by t ~200) |
| free p-n-p + lane, seeds 1 / 2 | the lower proton (body 0, −z) leaves first, as in §15.56 |
| free p-n-p + lane, hi-res | the same, faster (lower proton out by t ~150) |
| tilt 10° + lane, L_spin 0 | the tilt grows to ~33° (t 160), swings round, ends ~30° off in another direction; lane force −1100..−2000 |

Findings:
- **n-p-n is a squeeze instability.** The frozen screen pulls each outer neutron in (+400), but
  nothing holds the middle proton on the axis. A sideways slip of ~0.1 grows and the proton is
  pushed out sideways. On two seeds the neutrons then close up (gap 4.1 → 2.9) and the end
  screen shows them pulling toward each other (+100 / +50). On the others the gap stays at 4.4.
- **p-n-p always loses the lower proton first** (4 of 4 runs with §15.56). That is not noise.
  The through-flow runs one way along the axis, so the two ends of the chain differ.
- **Higher resolution separates faster.** The frozen lane well is stronger at h 0.125 (+219),
  but the free triples fly apart sooner. The deeper well does not give a lateral restoring force.
- **No windsock righting without the gyroscope either.** The tilt torque first increases the
  tilt (10° → 33°), so it is not restoring at this configuration. The tilted proton loses the
  lane at once.
- The missing piece in every free run is a lateral (sideways) restoring force on the axis. The
  lane gives a pull along the line of centres only.

### 15.58 tc58: sideways stiffness, tilt curve, flips, photon/antiphoton sweep (2026-11-21)

Two machines overnight with the same config as §15.56 (h 0.25). ESTELLE ran reference/tc58/q58e.sh
(the flips and the φ sweep). ISABELLE ran 16 queue jobs (the stiffness, tilt and electron runs).
Results are in reference/tc58. Every screen is frozen. Forces are the pair force minus the force
on the body alone. "Toward" means toward the partner; "relative sideways" means the force on the
displaced body minus the mean force on the others.

**Sideways stiffness (the middle body moved by dx along x):**

| run | relative sideways force on the middle body | pull along the axis on the end bodies |
|---|---|---|
| n-p-n + lane, dx 0 (§15.56) | 0 | +411 / +394 |
| n-p-n + lane, dx 0.05 | **+154 (outward)** | +374 / +343 |
| n-p-n + lane, dx 0.1 (2 seeds) | **+200 / +189 (outward)** | +333 / +315, +325 / +324 |
| n-p-n + lane, dx 0.2 | **+145 (outward)** | +229 / +210 |
| n-p-n, no lane, dx 0.1 | **−185 (restoring)**, plus +322 along y | −65 / −55 (the ends push apart) |
| p-n-p + lane, dx 0 (§15.56) | 0 | +41 / +57 |
| p-n-p + lane, dx 0.05 | −2 | **−145 / −120** |
| p-n-p + lane, dx 0.1 | +43 (outward) | **−404 / −354** |
| p-n-p + lane, dx 0.2 | +170 (outward) | **−1007 / −819** |

**Tilt curve (p-n + lane, gap 2.05, proton axis tilted toward +x; 0° = +61 from §15.56):**

| tilt | pull along the axis on the proton | sideways force on the proton (+x) | torque on the tilted axis |
|---|---|---|---|
| 2° | −68 | +196 | 100, **more tilt** |
| 5° | −332 | +321 | 200, more tilt |
| 10° | −813 | +373 | 229, more tilt |
| 20° | −1653 | +92 | 55, more tilt |
| neutron tilted 10° instead | −892 on the proton | −505 | 629 on the *untilted proton*, 15 on the neutron |

**Flips (p-n-p + lane, rotation on, free unless marked frozen):**

| run | outcome |
|---|---|
| frozen, middle neutron flipped | +54 / +72 (the default is +41 / +57) |
| frozen, all three flipped | +60 / +39 |
| free, middle neutron flipped | both protons leave together, symmetrically (each gap 2.04 → 3.9 by t 300) |
| free, all three flipped | the **upper** proton leaves first (gap 2.05 → 4.7); the lower one holds to t ~240 and then follows |

**Photon/antiphoton share φ (p-n, gap 2.05; the default is φ 0.667):**

| φ | without lane, p / n | with lane, p / n | net spin torque on the lone proton |
|---|---|---|---|
| 0.5 | −1739 / −78 | +48 / +36 | +6.1 |
| 0.8 | −1726 / −53 | +65 / +31 | −0.3 |
| 1.0 | −1712 / −63 | +61 / +42 | −1.3 |

At φ 1.0 the S− and N− intake is zero, as it should be. The lone-proton spin torque moves from
+6 to −1, and in the pair the neutron's goes from +6 to −5.

**Free electron at the proton's pole** (pe, start gap 2.5, mass 7e6, 10000 steps): at every φ
(0.5, 0.8, 1.0) it falls to contact (r 1.20–1.21) at about 65° from the pole and sits there. This
is the same as §15.56 at φ 0.667.

Findings:
- **The lane is a knife edge.** The pull exists only with the bodies exactly on the line and
  the axes exactly parallel. A 0.05 sideways slip, or a 2° tilt, gives a force that grows the
  error: an outward kick of about 150–200 that sets in at once and does not grow in proportion
  to the slip. A 2° tilt flips the pull along the axis to a push (+61 → −68), and the tilt torque
  makes the tilt worse. Near zero the slope is about 3000 per unit of slip and about 50 per degree
  of tilt. That explains why every free triple in §15.57 came apart.
- **In p-n-p the off-axis neutron unbinds the ends.** At dx 0.05 the protons are already pushed
  apart (−145). By dx 0.2 the push is about −1000. The relative sideways force is small;
  the failure is along the axis.
- **Without the lane the middle proton is held sideways (−185), but the ends push apart.** With
  the lane the ends pull together but the middle is pushed out. The lane trades sideways hold for
  pull along the line. One seed only; the +322 force along y (at right angles to the slip) is
  large and needs a second seed before it is trusted.
- **A tilted neutron steers the proton.** Tilting the neutron 10° hardly torques the neutron (15).
  The untilted proton instead takes a 629 torque and a −505 sideways push toward the point where
  the neutron's tilted beam crosses the proton's height (x ≈ −0.36). The proton is drawn to follow
  the neutron's beam. This is the first sign of an alignment response, but it runs body to body,
  not back toward the axis.
- **The flips give a mirror check, and it passes.** The proton that leaves first is always the one
  at the tail of the chain's axis direction: the lower one by default, the upper one with
  everything flipped. With only the middle flipped, both leave together. Flips barely change the
  frozen pull. So the one-sided breakup in §15.57 comes from the through-flow direction, not from
  a bias fixed in the lab frame.
- **φ does not change the pair forces** (all within ±15 of each other, both with and without the
  lane). It only moves the spin torques, as expected. The electron's hold point does not depend
  on φ.
- Next: find a mechanism that gives a sideways restoring force on the axis without losing the
  lane's pull, for example through-flow that narrows toward the axis, or rotation or gyroscopic
  coupling that turns the outward kick into precession. The photon-mix knob (born-larger photons,
  hit box = the outer spin radius) is the other open item. Resolution and photon-count work
  comes after these.

### 15.59 tc59: photon mix, the pole-axis jet, field normalisation (2026-11-20 to 2026-11-23)

Test knobs only, all off by default: `CFM_P_MIX` (ambient photons born at levels 0-3, even mix),
`CFM_P_MASS` (mass doubles per level), `CFM_P_SIZE` (hit box = the outer spin radius, so a pair's
cross-section scales by ((m_a+m_b)/2)^2), `CFM_P_PREFILL` (start from a filled ball),
`CFM_P_CAPX` (photon slots per full ball, memory only), `CFM_P_CELLS` (crowded-cell locator plus
pole-axis column profile) and `CFM_P_NORM` (below). Frozen p-n at 2.05, R_D 6, h 0.25, random
inner spins, ISABELLE (RTX 5060). Results in reference/tc59.

**The jet.** With hit box + mass, the cells on the pole axis fill to 1000-3000 photons (field ~115).
The axis profile shows a co-moving outgoing jet: the neutron's through-beam leaves the pole at
speed 1, 100% outward, and entrains field photons, growing ~4x from 1 to the edge of the ball. It
is the same at R_D 5 and 6 (not an edge effect). It needs both knobs: mass alone spreads the beam,
the hit box alone scatters it within ~1. With both, the field is collision-saturated (~1500 hits
per photon). Mathis's open field is nearly collisionless away from matter (push2.pdf, encel2.pdf,
brookh.pdf), so the jet is an artefact of the field's collision rate, not physics we want.

**TDR.** At R_D 7 and 7.5 ISABELLE loses the device. The cause is the Windows GPU watchdog
(System event 4101): crowded jet cells push the collide kernel's round loop past 2 s. Memory is
fine (5.1 of 8 GB). Workaround: R_D <= 6 on Windows. Linux (rented) has no watchdog.

**Field normalisation (`CFM_P_NORM`, MixNorm).** The even mix has mean birth mass <m> = 3.75 and
pair hit-box factor <((m_a+m_b)/2)^2> = 17.66.
- `mass`: every photon's mass / <m>, sigma / <m>. Same total field mass with fewer equivalent
  photons (the user's dark-mass argument: bigger photons, fewer needed). The field still collides
  17.66 / 3.75 = 4.7x as often as the one-size field.
- `path` (option B): sigma / 17.66, so the mean free path matches the one-size field (0.3).
- `masspath`: both.
λ 0.3 itself came from the §15.5 density sweep; the 19x recycling figure (§14.3) is only a
possible later anchor.

**Full p-n runs** (frozen, pair minus alone, negative = apart):

| run | proton push | neutron push | captures/tu p / n | field collisions /tu | pole-axis jet |
|---|---|---|---|---|---|
| one size, k0 | −1758 | −68 | 8919 / 7854 | 15.3M | none |
| hit box only | −114 | −4 | 5023 / 4550 | — | none |
| mass only | −9480 | −450 | 8923 / 7872 | — | none |
| hit box + mass | −5373 | −155 | 6144 / 5784 | 338M | yes, edge cells 1000-3000 |
| + norm mass | −2759 | −37 | 7764 / 7560 | 98.5M | yes, edge ~770-950, ~3500 hits/photon |
| + norm masspath | **−3149** | −115 | 8908 / 8260 | 22.4M | **none** (flat ~125, ~450 hits/photon) |

- Mass-matching alone halves the push but keeps the jet (MAX_CELL warnings during the warm-up).
- masspath gives a flat field and k0-like take-in, with the push 1.8x k0. The extra push comes
  mostly from the neutron's beam (from n1 −1278 on the proton's N face vs −761 in the mass run)
  and from the ambient shadow on both faces.
- Short runs (h_axis_*): path alone removes the jet too, but its push (−10197) is far from both.
- Gates 24/24 pass with cfm59h.

**H atom under masspath** (free electron from 2.5, proton fixed, 10000 steps, 3 seeds, ISABELLE,
~104 min each, no over-full cells): the electron settles at ~1.2 in every seed and stays to the
end of the run (t 591). Share of logs within 1.35: 78% / 75% / 68% (seeds 1 / 2 / 49344; one-size
k0 97%). Seeds 2 and 49344 make one excursion each (to 2.9 and 2.8) and come back. The heavy mix
without normalisation (one seed) never settled and was at 4.65 when the run stopped at t 272.
The fixed proton carries a self-force ~280 along z under the mix (k0 ~110, mostly x); it is
fixed, so it does not move the atom, but a free proton would feel it.

Open: whether masspath is the physical choice (user's call); the rented resolution ladder (docs/VAST_HITBOX_PLAN.md) should now use masspath.

### 15.60 tc60: the lone proton's self-push follows the field's majority species (2026-11-24)

Under the §15.59 masspath mix (hit box + mass, even mix, R_D 6, pre-filled, seed 49344) a lone
fixed proton feels ~+280 per unit time toward its own north pole (k0 one-size field: +23). New test
knobs: `CFM_F_PAIR` letter `a` = antiproton (the proton with every spin sign reversed: shell signs
PROTON_STATES[1], inner and tier-1 signs all −1; user 2026-11-24), `CFM_D_LONEAXIS` (the lone body's
spin axis) and `CFM_D_LONEONLY=1` (stop after the lone calibration). 24/24 gates pass (cfm60).
ISABELLE ran q60_a..f, ESTELLE reference/tc60/q60e.sh; results in reference/tc60.

| body | axis | photon share φ | push along its own axis | sideways | pole taking the majority species (spin in) |
|---|---|---|---|---|---|
| proton | +z | 2/3 | +280 (repeat of §15.59, identical) | 117 | S, photons 14.8 vs N 4.6 |
| proton | −z | 2/3 | +307 | 106 | S, photons 15.3 |
| proton | 45° | 2/3 | +266 | 77 | S, photons 14.7 |
| proton | +x | 2/3 | +235 | 94 | S, photons 14.1 |
| proton | +z | 1/2 | +10 | 28 | even (~9.4 each) |
| proton | +z | 1/3 | −287 | 95 | N, antiphotons 15.2 |
| antiproton | +z | 2/3 | −299 | 83 | N, photons 15.3 |
| antiproton | −z | 2/3 | −244 | 130 | N, photons 14.3 |
| antiproton | 45° | 2/3 | −274 | 115 | N, photons 14.4 |
| antiproton | +z | 1/3 | +278 | 81 | S, antiphotons 14.5 |

- The push sign = (majority species of the field) x (body handedness): flipping φ flips it, φ 1/2
  removes it, the antiproton reverses it, and flipping both restores it. It follows the body's
  axis in every orientation; the tilting torque is single digits.
- Mechanism in the push-by-source table: the pole that takes the majority species is hit about as
  often (+4%) but ~37% harder (proton φ 2/3: S ambient +837 vs N −610), plus a little from own
  recaptured emission. Emission recoil is ~0. The intake is the whole ball (no selective-pole rule
  in the engine), so the species-by-pole split is emergent, and it matches Mathis's selective poles
  (photons in at the south, antiphotons at the north, for the proton).
- The propeller reading (handedness alone, little φ dependence) is refuted.
- The sideways part (77-130, 28 at φ 1/2) has no fixed lab direction; unexplained, likely one-body
  sampling noise at this length (it vanishes in symmetric pair screens).
- Implication: in an isotropic field a free proton would self-propel along its axis (~280 / 7e6
  mass), with nothing to turn it. Mathis's real fields are directional; the next test is whether a
  directional field (more photons from one side) turns the axis, i.e. the "righting" question.

### 15.61 tc61: headwind, the lone proton moving through the field (2026-11-24)

User idea (2026-11-24): instead of building an Earth-like up/down field, move the field with the body, as
in the old linear-motion sim. New test knob `CFM_D_WIND "x,y,z"` (in c, off by default,
`DsmcEngine::set_wind`): the ambient field drifts at W through the sim frame, the body's rest frame. A body
moving at V through a still field is W = −V.

- **Inflow:** each ambient photon draws its direction d from the field's own distribution and moves at
  c·d + W. Inflow is weighted by |c·d + W| (rejection), and the line is placed on the disk perpendicular to
  c·d + W. The rate is n_a πR_D² (1 + W²/3). Spins (outer and inner levels, helicity) are set from d, not
  from the sim-frame direction.
- **Pre-fill:** drifts too (W is set before `prefill_ball`).
- **Photon-photon contacts:** worked in the field's frame. Subtract W, collide, pin each speed to its own
  field-frame incoming speed (BodyFree), then add W back. The |v1 − v2| rate kernel is already
  frame-free. Helicity is read along the field-frame direction.
- **Body contacts, emission, the maze and electron recycling:** stay in the body frame (emission at c from
  the emitter).
- **The test:** the lone calibration prints force along V, torque about axis × V̂ ("turning the axis toward
  V"), and the measured field drift at r 2–5.
- **The drift holds:** measured within ~5% of the set value in every run (e.g. −0.0508 for −0.05).
- **Wind off is unchanged.** 24/24 dsmc gates pass with the new binary (cfm61) on ISABELLE.

Settings as §15.60 (masspath mix, R_D 6, h 0.25, pre-filled, seed 49344, lone fixed body, warm 150, average
100). Results in `reference/tc61`. Force and torque are per unit time. "Along V" = along the direction of
motion (negative = net force opposing the motion).

| run | V (c) | axis vs motion | force along V | across | torque turning axis toward V | other torque |
|---|---|---|---|---|---|---|
| proton (§15.60) | 0 | — | (+280 along axis) | 96 | — | single digits |
| proton | 0.01 | north pole first | +182 | 126 | 0 | 7 |
| proton | 0.02 | north first | −55 | 124 | 0 | 17 |
| proton | 0.03 | north first | −294 | 184 | 0 | 14 |
| proton | 0.05 | north first | −641 | 65 | 0 | 26 |
| proton | 0.02 | south first | −312 (= +312 along axis) | 73 | 0 | 3 |
| antiproton | 0.02 | south first (its push direction) | −156 (+156 along axis; −299 at rest) | 206 | 0 | 15 |
| proton | 0.01 | tilted 30° | +150 | 53 | **+20** | 2 |
| proton | 0.02 | tilted 30° | −24 | 79 | **+20** | 5 |
| proton | 0.02 | tilted 90° | −83 (along its own axis +14) | 25 | −1 | 8 |

- **Top speed ≈ 0.017 c.** Moving along its own push (north pole first), the force falls through zero
  between V 0.01 and 0.02. A straight-line fit of the five points (0 to 0.05) gives about +320 − 19,300 V,
  zero at V ≈ 0.0165. A free lone proton in this field would therefore settle at about 0.017 c (~5,000
  km/s), not accelerate forever.
- **The antiproton mirrors it.** Moving along its own push (south first), its force changes by +455 at
  0.02, against the proton's −335 at 0.02. That is a similar size, so its top speed is ~0.013 c.
- **The response is lopsided.** Moving backwards (south first) at 0.02, the proton's force is +312 along
  its axis against +280 at rest: barely any extra drag (+32, inside the ~100 sideways noise). Forward at
  0.02 it loses 335.
  - The along-V force mixes drag with a change in the self-push itself, and this test cannot tell them
    apart.
  - Broadside (tilted 90°) at 0.02, the push along its own axis falls from 280 to +14, and the force
    against the motion is only 83.
- **A tilted proton is turned toward its motion.** At 30° tilt, both speeds give a torque of +20 about
  axis × V̂, turning the north pole toward the direction of motion. The other torque components are 2–5.
  At 90° it is −1 (none: the broadside position is a balance point), and at rest any tilt gave single
  digits with no fixed direction (§15.60).
  - A body without spin would weathervane its axis into its motion.
  - A spinning proton feels this torque as a gyroscope. A torque about axis × V̂ swings the axis around
    V (precession) at constant tilt. The tilt changes only through the small in-plane part, which is not
    resolved here.
  - The 30° torque is the same at V 0.01 and 0.02, so it is not proportional to V in this range.
- **Field frame:** "toward V" = the north pole faces the oncoming field. In a field that streams past a
  held proton (for example an Earth-like flow from one side), the same rule points the north pole
  upstream.

Not done: separating drag from self-push change, a free (integrated) body with spin angular momentum, and
other seeds. The across-V force (25–206) is the same unexplained sideways part as §15.60.

### 15.62 tc62: the free spinning proton in its own frame (2026-11-24)

User pick after §15.61 ("Free spinning proton"). New test knob `CFM_D_LONEFREE_T` (time units, 0 = off) in
`report_deuteron`, used with `CFM_D_LONEONLY=1`: after the lone calibration the proton is let go in its own
frame. It stays at the centre of the ball and the field drifts past at W = −V (§15.61 headwind). Each step
V += j/M, the body turns by the §15.21 rule (L = L_s·a + I·ω⊥; the torque minus its axial part changes L,
the axial part is reset to L_s, so a spinning body precesses like a gyroscope), then `set_wind(−V)` and
`set_body_poses` with the new axis. Mass, inertia and spin from `CFM_D_MASS`, `CFM_D_INERTIA`,
`CFM_D_LSPIN`; one log line every `CFM_D_LOG` steps (30 tu). Masspath mix, seed 49344, R_D 6, warm 150,
calibration 100, then 1200 tu free. Real values M 7e6, I 2.8e6, L_s 8.75e5 (§15.21).

| run | start | after 1200 tu | axis moved |
|---|---|---|---|
| b spin | V 0.017 along z, axis 30° off (toward +x) | V (−0.0047, −0.0037, +0.0058), |V| 0.0083; axis-V 72° | 0.8° |
| c no spin (L_s 0) | same | V (−0.0038, −0.0021, +0.0027), |V| 0.0051; axis-V 33° | 64° (followed V) |
| d spin, M I L all ÷10 | same | |V| 0.0008 (wandering, near rest); axis-V 30° | ≤ 2° |
| e spin, from rest | V 0, axis +z | V (−0.0086, +0.0018, +0.0059), |V| 0.0106; axis-V 56° | ~1° |

Run e, from rest: the push along the axis is +347 at first and falls as the body speeds up (+257 at t 120,
+78 at 360, +21 at 600). |V| peaks at 0.0136 at t 840, but V has turned 45° off the axis by then (toward −x,
+y), and |V| then falls (0.0119 at t 1050). At t 1200 it is 0.0106, 56° off the axis.

- **Spin holds the axis.** With the real spin the axis moved under 1° in 1200 tu (torque toward V averages
  ~+5 to +20 and keeps changing sign); without spin the same torque swung it 64°. The expected precession
  (~3°) is within that. The ÷10 body also held its axis to 2°.
- **The motion does not stay on the axis.** In every run V turns away from the axis, always the same way
  (toward −x and a little ±y), at a steady rate. The spinning body keeps its axis, so the tilt grows (30° to
  72°), the push along the motion falls (push × cos tilt), drag wins, and the body slows: 0.017 to 0.008 c
  (b), to near rest for the ÷10 body (d). Without spin the axis follows V and keeps ~32° behind it, but V
  still slows to 0.005 c (c).
- **What turns it is a sideways force that is there at rest.** The at-rest calibration gives the lone
  proton a force across its axis of 70–180 in every run since tc60, mostly (−x, +y): axis up (−96, +68),
  axis down (+87, +61), this run (−93, +55); the phi 1/2 run, with no self-push, has only 28. Across the
  free runs the same push acts on the body for the whole run (e: V_x falls by ~0.0011 per 100 tu, about
  70 force units at M 7e6). It is roughly a third of the axial push, so the self-propelled top speed of
  ~0.017 c (§15.61) is never reached along a straight line.
- **Open:** all runs use one seed (49344). The sideways force could be a property of the spinning body
  (it vanishes with the self-push at phi 1/2, and its x part flips with the axis) or a seed / grid effect.
  Other seeds, and the body turned about its own axis, would tell them apart.

Files: reference/tc62 (q62_a gates 24/24 on ISABELLE, q62_b..e outputs, q62e.sh), scripts/isabelle/queue62.

### 15.63 tc63: the lone proton's sideways force (2026-11-25; conclusion corrected in §15.64: it is the maze, fixed to the body)

User pick after §15.62 ("Test sideways force"): is the ~100 force across the axis that steered the free
proton real, or a seed / grid effect? New test knobs in `report_deuteron`'s lone calibration, all off by
default: `CFM_D_LONEROLL` (deg, turns the body about its own axis), `CFM_D_LONEPOS "x,y,z"` (moves it
off the grid centre), `CFM_D_CALBLOCKS` (prints the calibration in that many blocks). Proton at rest,
masspath mix, R_D 6, warm 150, calibration 300 tu in 3 blocks of 100.

| run | sideways force (lab x, y) | size | lab direction | along axis |
|---|---|---|---|---|
| seed 49344 (base) | (−95, +57) | 110 | 149° | +306 |
| seed 1 | (−53, −39) | 66 | 216° | +260 |
| seed 2 | (−58, −15) | 60 | 194° | +296 |
| seed 3 | (−35, −33) | 48 | 223° | +257 |
| base, roll 90° | (−70, −69) | 98 | 225° | +267 |
| base, roll 180° | (+65, −69) | 95 | 313° | +261 |
| base, half a cell off centre | (−56, +69) | 88 | 129° | +256 |
| seed 1, axis down | (+88, +89) | 125 | 45° | +204 |

- **Steady within a run.** The three 100-tu blocks agree to ~10–30 in each component, so a force of
  50–125 is several times the block noise. In §15.62's free run it held its direction for ~1000 tu.
- **Not the same from run to run.** Its lab direction spreads over 129°–313° (axis up), its size over 48–110.
  The mean of the 7 axis-up runs is (−43, −14), each component about 2 standard errors from zero: at most
  a weak lab-frame bias, not the main effect.
- **Not a property of the body.** New diagnostics `baryon_shells::tests::report_trace_mean` and
  `report_trace_c2` (ignored tests): the proton trace has a zero mean centre, and it is bunched along one
  diagonal of the equator (0.18 of the time in each of four octants, 0.07 in the other four; the neutron
  is even). But the whole body (ball centre, velocity, spin and level-9 maze frame) is exactly symmetric
  under a half turn about the axis with a half-period time shift. Rolled 180° it is the same body, so a
  sideways force fixed in the body frame is forbidden. Yet the 180° roll, same seed, reversed the force.
- **Not the grid.** Half a cell off centre changed it no more than a change of seed.
- **Reading:** the field around the lone proton settles into a lopsided state, steady over at least
  ~1000 tu, whose direction is set by the run's own history (the start, the seed, the body's phase). This
  is a hypothesis: which photons hold the state (the hit-box population near the body, the polar
  through-stream, the maze) is not measured. For the free runs (§15.62) it means the turn of the motion off
  the axis has a random direction run to run, but in any one run it is steady and about a third of the
  axial push.

Files: reference/tc63 (q63_a gates 24/24 on ISABELLE, q63_b..i, q63e.sh), scripts/isabelle/queue63.

### 15.64 tc64: the sideways force is the maze, fixed to the body (corrects §15.63) (2026-11-25)

Follow-up to §15.63 (user: get the lopsidedness test running). Lone proton at rest, masspath mix, R_D 6,
binary as tc63. Emergence runs: no warm-up, 300 tu printed in 30 blocks of 10 (`CFM_D_CALWARMT=0`,
`CFM_D_CALBLOCKS=30`); the others warm 150, 300 tu in 3 blocks.

| run | sideways force (lab x, y) | along axis |
|---|---|---|
| j emergence, seed 49344 | (−79, +70) | +238 |
| k emergence, seed 49344, roll 180° | (+89, −67) | +242 |
| m emergence, seed 1 | x −60 to −110 in most blocks, y ±40; 300-tu size 59 | +232 |
| l `CFM_D_POLAR=axial` | (−67, +62) | +236 |
| n `CFM_D_POLAR=axial`, roll 180° | (+65, −69), bit-identical to q63_h | +261 |
| o `CFM_D_MAZE=iso` | (−28, −40) | +24 |
| p `CFM_D_MAZE=iso`, roll 180° | (−25, −39) | +30 |

- **Fixed to the body.** Same seed, rolled 180°: the force reverses (j vs k), from the third 10-tu block on,
  and stays reversed for the whole run. It is set at once, not grown from noise. §15.63's "not a property
  of the body" was wrong.
- **Where §15.63's symmetry argument failed.** `report_trace_c2` checked the trace (ball centre, velocity,
  spin, ball frame): it is half-turn symmetric with a half-period time shift. But the swept maze
  (`dsmc_move.wgsl` `maze_contact` / `maze_local`) is framed by the body pose times a turn by the level-9
  angle about the axis, and the level-9 angle comes back to the same value after that time shift (8 × π/2 =
  4π). So rolling the body 180° puts the maze half a turn round from where the trace's own symmetry
  would carry it: body + maze has no half-turn symmetry. The maze's start patch (chosen by helicity; fallback
  direction (1, 0, 1)/√2) is not axisymmetric, so a fixed phase between maze and trace gives a fixed sideways push.
- **The maze makes it.** With the maze replaced by isotropic re-emission (o, p) the sideways force drops to
  ~48 and no longer turns with the roll (same lab direction both runs: a seed / lab residual). The push
  along the axis drops too, from ~+260 to +24 / +30.
- **Consequence for §15.60–15.62.** The lone proton's self-push (~280 along the axis) and its sideways
  partner both come from the swept maze. The majority-species × handedness pattern (§15.60), the top speed
  (§15.61) and the free-body drift (§15.62) are properties of the maze rule, which is a modelling rule
  (§15.9), not something derived.
- `CFM_D_POLAR=axial` changes nothing here (bit-identical): polar release is not used in this setup.

Files: reference/tc64 (q64_j..p, q64e.sh, q64e2.sh), scripts/isabelle/queue64.

### 15.65 tc65: averaged maze — sideways force gone, push along the axis stays (2026-11-25)

User: test the averaged maze. New test knob `CFM_D_MAZEPHASE=random` (`RoughParams::maze_random_phase`,
off by default; `maze_mode` bit 26): each maze capture adds a random turn (0..2π, draw 250) about the body
axis to the swept maze angle, so the maze is averaged round the axis instead of phase-locked to the trace.
The maze rule itself (start patch, tries, exit speed) is unchanged. Lone proton at rest, masspath mix, R_D 6,
warm 150, 300 tu in 3 blocks.

| run | sideways (lab x, y) | size | along axis |
|---|---|---|---|
| b averaged, seed 49344 | (+2.7, −3.5) | 4.4 | +243.5 |
| c averaged, seed 49344, roll 180° | (+7.1, −6.8) | 9.9 | +237.9 |
| d averaged, seed 1 | (+6.4, −3.3) | 7.1 | +311.9 |
| e averaged, seed 1, axis down | (+10.4, −3.8) | 11.0 | +225.2 (force −225 in z) |
| for comparison: locked maze (tc63/64) | | 48–131, turns with roll | +200 to +260 |
| for comparison: isotropic (tc64 o, p) | (−28, −40) | ~48 | +24 / +30 |

- **The sideways force is gone.** 4–11 over 300 tu (block to block 6–26), no turn with the roll (b vs c).
  It was entirely the maze's fixed phase relative to the trace (§15.64). It is also below the ~48 lab
  residual of the isotropic runs, so that residual belongs to the isotropic rule, not to the field.
- **The push along the axis stays.** +238 to +312, about the locked value (~+260), ten times the isotropic
  value. It follows the body: flipped axis down (e) the force flips to −225. So the self-push of
  §15.60–15.62 is a property of the maze rule itself (where it releases captured photons relative to the
  poles), not of its phase lock. Whether that rule is right is the open question, not the averaging.
- Seed 1 gives +312 up and +225 down; seed 49344 +244 / +238 (roll). Seed spread ~±40.
- Gates 24/24 on ISABELLE with the knob in the build (default off).

Files: reference/tc65 (q65_a..e, q65e.sh), scripts/isabelle/queue65.

### 15.66 tc66: maze issues — averaged maze made default; the self-push is a lopsided intake that Mathis's "keep heading" release removes (2026-11-25)

User: get the maze issues ironed out. Lone proton at rest, masspath mix, R_D 6, warm 150, 300 tu in 3
blocks unless stated.

**1. Averaged maze is now the default.** `RoughParams::maze_random_phase` defaults to true (§15.65 showed the
phase lock alone made the body-locked sideways force). `CFM_D_MAZEPHASE=lock` restores the lock. The
GPU-vs-CPU maze gates (`twist_rough`) keep the lock, since the CPU law is phase-locked. Gates 24/24 on
ISABELLE with the new default.

**2. What the maze law does per photon** (CPU probe `maze::tc66_probe::report_maze_axial_bias`, ignored;
20k random arrivals per state and helicity):
- Every proton state escapes 100%, and the mean exit has **no axial component** for either helicity
  (|z| ≤ 0.002). The maze's emission direction cannot push along the axis by itself.
- Each helicity leaves as a **one-sided azimuth lobe** (mean exit (+0.65, +0.65, 0) for h = −1, the opposite
  for h = +1 in the maze frame). Locked to the trace this was the sideways force; averaged it cancels.
- The exit spin has a z part of ±0.135 whose sign is the body's z sign (handedness), the same for both
  helicities; helicity is kept (±0.974).
- Neutron states: all trapped, out of the pole set by helicity, as designed.

**3. Mathis's picture** (rhrule.pdf, bottom.pdf, pole.pdf, magmom.pdf): photons come in at the south pole and
antiphotons at the north; in the 2:1 field the south stream is about twice the north; photon charge is
emitted at about 30 N and antiphoton charge at about 30 S. So each species **keeps heading** through the
body: in at one pole, out on the far side of the equator. Our maze sends each species out symmetric about
the equator.

**4. Two test knobs** (off by default):
- `CFM_D_MAZESPIN=rigid` (`maze_rigid_spin`, `maze_mode` bit 27): the maze picks the exit, but the spin is
  carried rigidly from the start d0 to the exit (no maze spin imprint).
- `CFM_D_MAZELAT=heading` (`maze_keep_heading`, bit 28): an escaped photon is mirrored across the equator
  plane if it would leave in the hemisphere opposite to its arrival motion (v_in · axis); its spin is
  mirrored the same way (as a polar vector, so helicity is kept). Inner stacked levels are not mirrored.

| run | along axis | across | note |
|---|---|---|---|
| averaged (default), seed 49344 (q65_b) | +243.5 | 4.4 | blocks 259 / 256 / 216 |
| averaged, seed 1 (q65_d) | +311.9 | 7.1 | |
| averaged, φ 1/2 (q66_d) | −2.0 | 4.6 | no majority species, no push |
| averaged, antiproton (q66_e) | −222.7 | 8.1 | reversed, as §15.60 |
| rigid spin, seed 49344 (q66_b) | +224.6 | 18.7 | blocks 259 / 223 / 192 |
| rigid spin, seed 49344, 600 tu (q66_i, ESTELLE) | +158.4 | 8.8 | 6 blocks 129–177, steady |
| rigid spin, seed 1 (q66_c) | −3.4 | 14.2 | |
| rigid spin, seed 2 (q66_h) | +47.7 | 8.1 | blocks 68 / 49 / 26 |
| **keep heading, seed 49344 (q66_f)** | **+29.7** | 2.3 | blocks 37 / 40 / 13 |
| **keep heading, seed 1 (q66_g)** | **+1.2** | 12.5 | blocks 6 / 3 / −6 |

- **The averaged maze keeps the §15.60 pattern:** no push at φ 1/2, reversed for the antiproton.
- **Rigid spin is seed-dependent:** 0 to +225, sometimes steady over 600 tu. The maze's spin imprint feeds
  the push but is not the whole of it. (The two seed-49344 runs ran on different GPUs and do not repeat
  each other exactly; GPU atomics make runs non-bit-reproducible across machines.)
- **Keep heading removes it** in both seeds (+30, +1), to the size of the isotropic control (+24 / +30, §15.64).
- **Where the push lives:** not in recoil. The recoil of what the body sends out is −1.4 (averaged) and −6.9
  (keep heading). It is in the intake: ambient photons entering at the south pole push +845 against −639 at
  the north (averaged), +758 against −726 (keep heading). Pole collisions (s < 1, within 45°) N / S are
  133.6k / 110.0k (averaged) and 117.9k / 113.8k (keep heading); the selective-pole spin torque drops from
  17.0 to 4.7. The plain maze sets up a lopsided field around its poles, and the keep-heading release, by
  sending each species out on the side it was moving toward, balances it.
- Two seeds per heading case only; the size of the remaining push (0–30) is at the isotropic-control level.

**Open for the user:** adopt keep heading as the default maze release (it is Mathis's species route, and it
removes the self-push of §15.60–15.62); and whether to mirror inner stacked levels too.

Files: reference/tc66 (q66_a..i, q66e.sh, q66e2.sh), scripts/isabelle/queue66, rust/src/maze.rs tc66_probe.

### 15.67 tc67: keep heading adopted as the default maze release (2026-11-26)

User adopted §15.66's keep-heading release. `RoughParams::maze_keep_heading` now defaults to true
(`maze_mode` bit 28); `CFM_D_MAZELAT=maze` restores the §15.9 latitude-symmetric exit. With §15.66's averaged
maze, the default maze is now: random azimuth per capture, and each escape leaves in the hemisphere it was
moving toward (photons in at the south, out north of the equator; rhrule.pdf, magmom.pdf). The GPU-vs-CPU maze
gates (`twist_rough`) keep both off, since the CPU law has neither.

Check with no maze knobs set (lone proton at rest, masspath mix, R_D 6, warm 150, 300 tu in 3 blocks):

| run | along axis | across |
|---|---|---|
| q67_b default, seed 49344 (ISABELLE) | +29.7 | 2.3 (bit-identical to q66_f, so the default is wired as the knob) |
| q67_c default, seed 1 (ESTELLE) | −11.2 | 19.4 |

Gates 24/24 on ISABELLE (q67_a).

- Everything in §15.60–15.62 (self-push, top speed, free-body drift) was measured under the old maze and does
  not carry over; the pair and free-body results need re-running under the new default.
- Still open: inner stacked levels are not mirrored with the escape under keep heading.

Files: reference/tc67 (q67_a..c, q67e.sh), scripts/isabelle/queue67.

### 15.68 tc68: free proton and p–n pair under the new default maze (2026-11-26)

User: re-run the free proton, then the pairs, ISABELLE only. Binary = 00fd5e0 (averaged maze + keep heading,
§15.66–15.67). Same settings as tc62 (free body: M 7e6, I 2.8e6, L_s 8.75e5, 1200 tu) and q59_i (frozen p–n,
sep 2.05). Gates 24/24 (q68_a).

**Free proton from rest** (q68_b; old maze q62_e sped up to 0.0136 c by t 840, then fell to 0.0106 c at 56° off
the axis):

- |V| stays at 0.0005–0.0009 c for the whole 1200 tu, with no growth and no direction it keeps. The axis
  moved 0.7°.
- The self-propulsion is gone. What is left is a random walk at the noise level; the at-rest push is +37 ± ~20.

**Free proton moving at 0.017 c, tilted 30°** (q68_c vs old q62_b):

| t | new \|V\| | new axis–V | old \|V\| | old axis–V |
|---|---|---|---|---|
| 30 | 0.0164 | 30° | 0.0171 | 31° |
| 330 | 0.0106 | 33° | 0.0136 | 41° |
| 630 | 0.0068 | 39° | 0.0108 | 53° |
| 930 | 0.0044 | 43° | 0.0092 | 64° |
| 1200 | 0.0032 | 46° | 0.0083 | 72° |

- It now just slows down: drag of −25 to −60 along V. The decay is roughly exponential (τ ≈ 700 tu) and the
  speed is still falling at the end. The old maze's self-push held it near 0.008 c.
- V still turns slowly off the axis (30° → 46°), much less than before (→ 72°), because the sideways push
  that steered it (§15.62–15.64) is gone.
- The real spin holds the axis within 2° over 1200 tu (old: < 1°).

**Frozen p–n pair, sep 2.05** (force toward the partner, pair minus alone):

| run | proton | neutron | proton alone |
|---|---|---|---|
| q59_i old maze, seed 49344 | −3149 | −115 | +280 |
| q68_d new default, seed 49344 | −2480 | −94 | +37 |
| q68_e new default, seed 1 | −2454 | −75 | +6 |

- **Correction (§15.69):** negative here means pushed apart (the §15.59 convention), so this is a
  repulsion, not an attraction as first written; the free pair in q69_a/e flies apart. The p–n repulsion
  survives the maze change. It is about 22% weaker on the proton (−2480 / −2454 vs −3149) and agrees
  between seeds to 1%. The neutron's share is −94 / −75.
- The proton's alone value no longer carries a ~+280 self-push, so the pair difference is now almost all
  pair force.

Files: reference/tc68 (q68_a..e), scripts/isabelle/queue68.

### 15.69 tc69: free p–n pair and the lane pairs/triples under the new default maze (2026-11-26)

User: queue the free pair, then the lane runs, on both machines. Binary = cfm68 (00e02c7 code: averaged
maze + keep heading). Masspath mix as §15.59–15.68, seed 49344 unless noted. ISABELLE ran q69_a–d,
ESTELLE q69_e–h. Lane = CFM_D_PIPE=pn, PIPE_DEG 90, PIPE_LANE 1. Free runs: M 7e6, I 2.8e6, L_s 8.75e5.

**Sign correction.** "Force toward the partner/centre" is negative when pushed apart (§15.59). §15.68
called the frozen p–n −2480 an attraction; it is a repulsion (fixed there). The free pair below confirms it.

**Free p–n pair, no lane, started at contact (gap 2.05)** (q69_a seed 49344, q69_e seed 1):

| t | gap a | proton force a | gap e | proton force e |
|---|---|---|---|---|
| 10 | 2.07 | −2444 | 2.07 | −2367 |
| 50 | 2.50 | −2270 | 2.48 | −2195 |
| 100 | 3.72 | −1451 | 3.67 | −1335 |
| 150 | 5.39 | −511 | 5.29 | −440 |
| 200 | 7.25 | −226 | 7.08 | −171 |
| 260 | 9.59 | −276 | 9.32 | −201 |

- Both seeds fly apart at the same rate (they agree to 3%), and the run stops once the gap passes ~9.5. The push is
  almost all on the proton; the neutron feels −80 to +110. Axes stay within 1° and lateral drift is < 0.07.
- The proton is still pushed at −150 to −280 at gap 7–9.6, so the repulsion has a long tail.

**Frozen, with the lane, at contact (pair minus alone, + = toward the centre):**

| run | body forces | old (pre-masspath, old maze) |
|---|---|---|
| p–n, q69_b s49344 | p −150, n +36 | p +61, n +36 |
| p–n, q69_h s1 | p −36, n +66 | — |
| n–p–n, q69_c | n +631, p −66, n +613 | n +411 / +394 |
| p–n–p, q69_f | p −60, n +3, p +107 | p +41 / +57 |

- The lane still removes almost all of the −2480 p–n repulsion, but its sign on the proton is now negative in
  both seeds (−150 / −36), where the old maze gave +61. The neutron is pulled in (+36 / +66).
- n–p–n is the strong case: both outer neutrons are pulled in at +613 to +631, half again stronger than the
  old +400. The middle proton is pushed −66.
- p–n–p is lopsided: lower proton −60, upper +107, neutron ~0.

**Free triples with the lane** (q69_d n–p–n, q69_g p–n–p):

- n–p–n holds axially for ~220 tu: gaps stay 2.01–2.07 while the outer neutrons are pulled in at +400 to
  +650. But the middle proton drifts sideways (lateral 0.04 at t 130, 0.28 at 220, 1.0 at 310). Once it is
  off the axis a sideways force of up to +770 pushes it out, and it leaves (lateral 3.8 at t 591). The two
  neutrons stay together at 3.9–4.4 apart along the axis, with nothing between them.
- p–n–p comes apart from t ~100: the lower proton is pushed out first (−450 to −1200, gap 2.05 → 5.3),
  then the upper one (+265 to +885, gap → 3.9 by t 331), the same order as §15.57.
- As in §15.57, nothing pushes a body back onto the axis. The new maze makes the axial n–p–n bond stronger,
  but the triple still fails sideways.

Files: reference/tc69 (q69_a..h), scripts/isabelle/queue69.

### 15.70 tc70: the funnel, a sideways restoring force from the polar mouth (2026-11-26)

User: work on the restoring force, starting from the user's cone-wall idea (an off-centre beam spends its
momentum on the vortex wall, and the lopsided push brings the body back). Mathis gives the polar vortex
qualitatively: it reaches out into the field and bodies come in "on the same line" (ammon.pdf, stark.pdf).
He gives no cone angle.

**New test knob, off by default:** CFM_D_PIPE_FOCUS=f (`RoughParams::pipe_focus`, ballkey [50].y/.z, the
pipe turn in dsmc_move.wgsl). A piped photon is aimed at the axis point f body radii past the centre on its
way out, instead of running parallel to the axis. 0 = the centre (cone half-angle ≈ atan 0.222 ≈ 12.5°),
1 = the far pole (≈ 6.3°). Swirl runs are unaffected. The body takes the turn, as at the plain mouth. With
the bodies on the line the turns cancel. A beam arriving off-centre is turned inward on one side only, so
the body is pushed toward the beam. Gates 24/24. Binary cfm70; masspath mix, new default maze, lane on
(CFM_D_PIPE=pn, PIPE_DEG 90, PIPE_LANE 1), seed 49344.

**Frozen n–p–n, middle proton moved 0.1 along +x** (time-mean pair-minus-alone forces; sideways = x,
relative = proton minus the mean of the neutrons; + relative = outward):

| run | neutron x | proton x | neutron x | relative sideways on the proton | pull on the neutrons |
|---|---|---|---|---|---|
| q70_a no funnel | −63 | +262 | −43 | **+315 (outward)** | +541 / +499 |
| q70_b focus 0 | +51 | −75 | +30 | **−116 (restoring)** | +433 / +473 |
| q70_c focus 1 | +159 | +18 | +149 | **−136 (restoring)** | +458 / +486 |

**On the line (dx 0):** no funnel +631 / +613 (§15.69), focus 0 +597 / +580 (q70_f), focus 1 +662 / +693
(q70_d). The proton's force along the axis stays small (−25 to −66).

- **The funnel turns the sideways force from outward to restoring.** It goes from +315 to −116/−136. The
  pull on the neutrons stays (−10 to −20% when displaced; on the line it is unchanged within noise).
- They act differently: focus 0 pushes the proton back (−75); focus 1 leaves it in place and pulls both
  neutrons toward it (+150). The relative force is the same either way.
- The old maze at dx 0.1 (§15.58) gave +200 outward. The new maze without the funnel gives +315.

**Frozen p–n, proton tilted 5° (q70_g focus 1 vs q70_h no funnel):** sideways +211 vs +259, push apart
−563 vs −596, torque across the axis −147 vs −206 (same sign). **The funnel barely touches the tilt
problem.** The tilted proton is still pushed apart, and the torque is only about 30% smaller.

**Free n–p–n with the lane** (M 7e6, I 2.8e6, L_s 8.75e5, 10000 steps = 600 tu; tc69 q69_d without a
funnel let the proton out from t ~220, lateral 3.8 by t 591):

- **focus 1 (q70_i): holds for the whole 600 tu.** The gaps stay 2.01–2.18 and the proton is 0.36 off the
  line at the end. But the chain slowly bends, and the proton's axis starts to tilt from t ~400 (about 5°
  at t 500, 20° at t 591). That tilt is still growing at the end.
- **focus 0 (q70_j): holds to t ~360,** then the upper neutron leaves (gap 2.0 → 5.9 by t 591). The proton
  tilts about 13° and follows the lower neutron.
- The sideways failure of §15.57/§15.69 is fixed by the funnel. What is left is the tilt: an untilted
  axis is not restoring, as §15.58 found, and the funnel only weakens that torque.

Files: reference/tc70 (q70_a..j), scripts/isabelle/queue70.

### 15.71 tc71: tilt, aiming the funnel upstream of the centre (2026-11-27, ISABELLE only)

User: work on tilt. No code change: CFM_D_PIPE_FOCUS (§15.70) already takes negative values, which aim
the piped photons at an axis point between the entry pole and the centre. Binary cfm70; same settings as
§15.70 (masspath mix, default maze, lane, seed 49344).

**Why a negative focus should help.** The torque on the body is minus the change in the photons' angular
momentum about its centre. The partner's beam arrives on a line close to the centre, so it brings little
angular momentum in, and the turn torque is set by the line the photon leaves on. Parallel (the plain
lane) or aimed past the centre (f > 0), the line misses the centre on the tilting side and the torque
adds to the tilt. Aimed at the centre (f = 0) there is no turn torque. Aimed before the centre (f < 0)
the photons cross the axis inside the body and leave on the other side, and the turn torque turns the
axis back.

**Frozen p–n, proton tilted 5°** (proton; time means; torque + = back into line, push − = apart):

| focus | torque on the proton | from the neutron's beam (N entry) | sideways | push apart |
|---|---|---|---|---|
| none (q70_h) | −206 | −231 | +259 | −596 |
| +1 (q70_g) | −147 | — | +211 | −563 |
| 0 (q71_a) | −76 | −100 | +162 | −595 |
| −0.25 (q71_f) | −20 | −49 | +100 | −706 |
| −0.5 (q71_b) | **+50** | **+40** | **+19** | **−1308** |

- The torque moves in the predicted order and changes sign between −0.25 and −0.5. Almost all of the
  change is in the neutron's beam entering the proton's north pole.
- The price is the push apart. At −0.5 the photons fan out of the proton's far (south) pole. That fan
  blocks ambient arriving from the south (its push toward the neutron +263 → +81), and more of the
  neutron's photons are caught at the south pole (−383).

**Frozen n–p–n, focus −0.5:** proton 0.1 off the line, relative sideways −81 (restoring, weaker than
−116/−136 at f 0/1), neutron pull +313 / +327; on the line, pull +434 / +422 (f 0/1 gave +580..+690).

**Free n–p–n** (as §15.70, 600 tu):

- **−0.5 (q71_e):** the proton's axis now stays within ~3.5° the whole run, but the proton slides out
  sideways (diagonally in x and y) from t ~250, leaves by t ~400, and the chain is apart by t 591 (gaps
  ~5). The weaker sideways hold and weaker neutron pull lose before the tilt does.
- **−0.25 (q71_g):** holds to t ~450 (gaps 2.01–2.27). The proton tilts to ~6° by t 450 and is then
  pushed out along the axis and sideways (gaps 3.3 / 2.6 at t 591).
- Neither beats focus 1 (q70_i, held 600 tu, tilting at the end).

**Result.** A single fixed focus trades tilt against lateral hold and pull. Aiming upstream fixes the
tilt torque but weakens the sideways hold and pushes the pair apart, so the free chain fails sideways
instead. The funnel stays a test knob, off by default.

Files: reference/tc71 (q71_a..g), scripts/isabelle/queue71.

### 15.72 tc72: aim set by entry offset (2026-11-27, both machines)

User: try the offset-set aim (one of the two follow-ups of §15.71). **New test knob, off by default:**
CFM_D_PIPE_FOCUS_EDGE=e (`RoughParams::pipe_focus_edge`, ballkey [50].y = 2 and [50].w, the pipe turn
in dsmc_move.wgsl). With CFM_D_PIPE_FOCUS=c also set, the aim point moves linearly with the photon's
entry offset from the axis: focus c on the axis, e at the mouth's edge (offset 0.222 r). The edge photons
carry the tilt torque (long lever arm); the core carries most of the far-pole fan and of the pull. Unset =
a single focus (bit-identical). Gates 24/24. Binary cfm72; settings as §15.70/§15.71. ISABELLE ran
c 1 → e −0.5, ESTELLE c 1 → e −1.

**Frozen p–n, proton tilted 5°** (torque + = back into line; push − = apart):

| aim | torque on the proton | from the neutron's beam (N entry) | sideways | push apart |
|---|---|---|---|---|
| focus 1 (q70_g) | −147 | — | +211 | −563 |
| focus −0.5 (q71_b) | +50 | +40 | +19 | −1308 |
| 1 → edge −0.5 (q72_a) | −4 | −35 | +89 | −770 |
| 1 → edge −1 (q72_d) | **+167** | **+161** | −42 | −1392 |

**Frozen n–p–n** (relative sideways on the proton at dx 0.1, − = restoring; pull on the neutrons):

| aim | relative sideways | pull, dx 0.1 | pull, on the line |
|---|---|---|---|
| focus 1 (q70_c/d) | −136 | +458 / +486 | +662 / +693 |
| focus −0.5 (q71_c/d) | −81 | +313 / +327 | +434 / +422 |
| 1 → edge −0.5 (q72_b/g) | −249 | +405 / +432 | +556 / +554 |
| 1 → edge −1 (q72_e) | **−495** | +200 / +196 | — |

- The edge aim gives a much stronger sideways hold than any single focus (−249, −495). A displaced
  proton's partner beams enter near the mouth's edge, and turning them upstream turns them hard.
- The tilt torque scales with the edge value: ~0 at −0.5, +167 at −1. The push apart of a tilted pair
  grows with it (−770, −1392), and the n–p–n pull drops (+200 at −1).

**Free n–p–n** (as §15.70, 600 tu):

- **1 → edge −1 (q72_f): holds the whole run, with the proton on the line.** Gaps 2.00–2.11, the proton
  within 0.09 of the centre (focus 1, q70_i: 0.36 off at the end). The proton's axis still tilts, and the
  tilt relative to the line between the neutrons grows 0.03 → 0.15 (~9°) from t 300 to 571. At the same
  time its azimuth turns 80° → 176°. The axis precesses about the line while the tilt grows, as a
  spinning body does under a restoring torque: the torque turns the spin axis around the line rather than
  back onto it. The chain as a whole also turns slowly (neutrons ±0.3 off the z axis by t 591).
- **1 → edge −0.5 (q72_c):** holds to t ~480, the proton tilting ~6°, then the proton is pushed out
  sideways (0.69 off at t 591).

**Result.** The edge aim fixes the sideways problem outright and, at −1, gives a righting torque. The
free chain now holds at least 600 tu. What is left is the spin: a restoring torque alone gives precession,
not alignment. Holding the axis needs something that damps the precession. None of the present rules
does this. The funnel and the edge aim stay test knobs, off by default.

Files: reference/tc72 (q72_a..g, q72e.sh), scripts/isabelle/queue72.

### 15.73 tc73: long runs, second seed, and where the tilt growth comes from (2026-11-28, both machines)

User: run longer and a second seed of the 1 → edge −1 aim (§15.72), and research Mathis for a mechanism
that damps the precession. **New, log only:** the free-run log line gains `tilt split deg R A` per body
(shell_gates.rs, report_deuteron). The window torque on each body, with its axial part and its alone
self-torque removed, is split against the chain line l (n0 → n2): R = torque along a × l (+ turns the
axis toward the line), A = −torque along the tilt direction (+ pulls the spin back toward the line,
damping the tilt of a spinning body; − grows it). No change to the physics; gates 24/24 (cfm73). The GPU
runs are not bit-identical between runs (q73_c vs q72_f, same seed), only statistically the same.
Settings as §15.72: free n–p–n, M 7e6, INERTIA 2.8e6, LSPIN 8.75e5, aim 1 → edge −1.

**Long runs, 1200 tu (cfm72).** Neither seed holds.

| t | seed 49344 (q73_b, ESTELLE): tilt to line / proton off the line | seed 1 (q73_a, ISABELLE) |
|---|---|---|
| 300 | 1.7° / 0.00 | 0.6° / 0.02 |
| 400 | 3.6° / 0.03 | 1.9° / 0.01 |
| 500 | 5.0° / 0.04 | 4.2° / 0.03 |
| 600 | 11.1° / 0.16 | 7.7° / 0.07 |
| 700 | 15.8° / 0.77 | 13.7° / 0.30 |
| 800 | apart (off 2.4) | apart (off 1.3) |

The tilt grows roughly exponentially (e-fold ~120–160 tu) in both seeds and the lab azimuth turns the
same way in both: a systematic instability, not noise. The proton stays on the line until the tilt
passes ~8–10°, then slides out.

**Tilt split (cfm73, 600 tu; q73_c seed 49344 on ISABELLE, q73_d seed 1 on ESTELLE)**, proton, binned
by tilt to the line:

| tilt | R (49344) | A (49344) | R (1) | A (1) |
|---|---|---|---|---|
| ~0.4° | +41 | −94 | +47 | −112 |
| ~1.8° | +32 | −398 | +77 | −443 |
| ~3.9° | +111 | −707 | +56 | −590 |
| 7–9° | +22 | −1112 | +56 | −291 (breaking up) |

The tilt-growing part A is −150 to −300 per degree and dominates; the righting part R is small. A ≈ −700
at 4° gives a tilt rate |A|/L_s ≈ 0.05°/tu, the observed order (0.02–0.05°/tu).

**Frozen n–p–n, proton tilted 5° (q73_e, seed 49344):** the torque on the proton is (+17, −307, −2):
R = +307 (righting), A = −17. The neutrons get 150 / 143, turning their axes away from the proton's
tilt. So in a still body the torque is almost all righting; in the free chain the same-sized torque has
turned ~70° toward growing the tilt. Seed 1 (q73_f, ESTELLE): R +297, A +1, the same.

**The follower push is visible in the same frozen runs.** With the proton tilted toward +x, the lower
neutron is pushed −x (−135 / −104) and the upper +x (+129 / +211), seeds 49344 / 1: each neutron is
pushed sideways the way the proton's axis points at its end. That is the force that swings the line
after the proton's axis in the free run.

**Why: the line chases the proton.** In the free run the neutrons' axes stay on the lab z axis (within
~0.02 throughout), but the line between them turns, following the proton's axis with a lag of 40–60°
in azimuth (q73_c: t 300 proton az 153° line 119°; t 501 −142° vs 180°; t 591 −101° vs −159°). The
proton's beams push the neutrons along the proton's axis, so the neutrons move sideways and the line
swings toward where the proton points. The proton is turned toward the line, the line toward the proton;
each follows the other with a lag, and the pair circles while the tilt grows. Measured against the
neutrons' axes instead of the line, the same torque is −300 (turning away from the beam direction) at
3–7°. The beam forces are follower forces: they act along the emitter's axis, not along the line of
centres. A system held by follower forces is not conservative and can flutter (Beck's column); damping
added to such a system need not stabilise it.

**Mathis research (search_mathis).**
- nmr.pdf: the nucleus does not precess; the pole is held by the stream channelled through it. Real
  wobbles come from a "lateral imbalance" of the particles, not from a field torque.
- nuc2.pdf: the nuclear pole is a very tight channel; photons there take edge hits with the proton they
  pass through, "like friction, or a pull" (Velcro). The nucleus is held by charge, all disks at right
  angles, protons stacked pole to pole.
- super.html, strong.html: a gyroscope precesses because its centre is fixed relative to the force;
  stacked spins are kept orthogonal so as not to interfere gyroscopically.
- pauli.pdf: atoms turn to take charge in at the south pole when they can.

Estimates: channel friction against the axis motion, and the spin carried in by beam photons, are both
100–1000× too small to damp the precession against L_s 8.75e5. Neither addresses the finding above:
the problem is not missing damping but a positive feedback in which the neutrons follow the proton's
beam. In Mathis's picture the stacked nucleus shares one channel; a neutron sitting in the proton's
beam would turn its own axis to the beam (his neutrons channel pole to pole along the stream), so the
beams would stay on the line. Here the neutrons' axes do not turn with the line.

**Result.** The 1 → edge −1 chain lives ~600–750 tu in both seeds. The tilt grows because the chain
line follows the proton's axis (follower force from its beams), not because a damping term is missing.
Candidates (user's call): (a) measure the follower push against tilt (frozen, a few tilts) to size it;
(b) let the neutrons' axes turn toward
the stream through them (a neutron alignment rule, Mathis's pole-to-pole channel), so the beams follow
the line; (c) the scaffold CFM_D_RDAMP as a test of whether damping alone helps (flutter theory says
it may not). Funnel and edge aim stay test knobs, off by default.

Files: reference/tc73 (q73_a..f, q73e*.sh, progress files), scripts/isabelle/queue73.

### 15.74 tc74: a neutron axis rule (2026-11-28, both machines)

**Idea.** In Mathis's neutron the charge channel runs pole to pole (nmr.pdf, nuc2.pdf), so in a chain the
neutron's axis should line up with the stream through it. tc73 found that the neutron axes stay on lab z while
the chain line swings after the proton's axis. The test: let each neutron's axis turn toward a target direction s
at rate κ. This is a test knob only, off by default:

- `CFM_D_NALIGN=κ` (0 = off) sets the rate.
- `CFM_D_NALIGN_T` (10 tu) is the averaging time for s.
- `CFM_D_NALIGN_SRC` picks s:
  - `stream`: the source tally's other-body momentum into the neutron, each category flipped onto the axis side before summing.
  - `sum`: the raw sum.
  - `paxis`: the nearest proton's spin axis (the control).
- `CFM_D_NALIGN_MODE` picks how the turn is applied:
  - `turn` (default): turns q and L directly toward s at rate κ per radian of misalignment.
  - `torque`: a conservative torque a×s, which needs CFM_D_RDAMP to settle.
  - `push`: the first, faulty form.

All runs: free n-p-n, aim 1 → edge −1, seed 49344, 1200 tu.

**The first form was faulty (q74_a–d).** `push` added L along the target, (s − a(s·a))·κ·L_s. Under the gyro
update (ω = L⊥/I, axial part reset to L_s) that does not pull the axis in. It acts as a follower torque that pumps
the tumble: the toy (reference/tc74/gyro_toy.py, no field) takes a 17° tilt to 65° by 240 tu and to 90° by
600 tu. The aligning torque is a×s (from the potential −a·s), and it precesses without damping. Every `push` run
shows the fault:

- q74_a (sum, κ 0.05, stopped ~700 tu): neutrons 64° from the line by 100 tu; the proton slid out and the chain came apart.
- q74_b (sum, κ 0.01): neutrons to 75° by 600 tu; apart by ~450 tu.
- q74_c (stream, κ 0.02): neutrons 80° by 450 tu; proton 0.35 off at 200 tu, apart after.
- q74_d (paxis, κ 0.02, stopped ~880 tu): the target was ~lab z, yet the neutrons went 0.3° → 52° → 88° at 100/400/800 tu, as in the toy.

These say nothing about the idea itself.

**Fixed rule (`turn`, κ 0.02).** In the toy the tilt goes 17° → 1.6° in 120 tu and stays at 0.

- **q74_e, source stream:** the neutron axes do track the line (≤10°, mostly 1–3°). But the proton's
  tilt-growing torque grows: A −430..−907 at 100–350 tu, against −150..−300 per degree in tc73. Its tilt reaches
  ~10°, it is pushed off the line from ~350 tu (0.39 at 400, 1.7 at 500), and it is apart by ~550 tu. That is
  worse than no rule (600–750 tu).
- **q74_f, source paxis (neutron axes kept parallel to the proton's):** **holds the full 1200 tu**, the first free
  n-p-n to do so. The proton's tilt stays ≤4° to ~950 tu, then rises to 6–12° at 1050–1150 tu; it stays within
  0.18 of the line and the gaps stay 2.0–2.35. Its torque now has a large righting part: R +250..+550, against
  +20..+110 in tc73. The tilt-growing part A swings sign. The last 200 tu show tilt starting to grow, so this may
  be a much slower version of the same loop and not a fixed point.

**Reading.** The direction the neutron points matters. Parallel to the proton (a coaxial stack) gives the proton
a strong righting torque from the neutrons' beams and beats the follower loop. Pointed along the measured local
stream, the neutron tilts a little differently from the proton, and its beam then adds to the tilt-growing torque.
`paxis` is a control, not physics: a neutron has no way to read the proton's axis except through the field.
Physical candidates: an s that weights the proton's beam (a neutron's intake from the nearest proton along the
pole), or a coupling between the bodies' spins through the shared channel. Seed 1 and a run past 1200 tu would
show whether q74_f really holds.

Files: reference/tc74 (q74_a..f, q74e*.sh, progress files, gyro_toy.py), scripts/isabelle/queue74.

### 15.75 tc75: a contact shaped like the trace (2026-12-20)

**Why.** q74_f held only with a control rule (neutron axes copied from the proton's). Mathis gives two
reasons a neutron's axis follows the proton's:

- neutron.pdf: "the charge moving through the nucleus will make them spin just like the protons. The
  neutrons and protons will align their axes."
- stack.html: the alpha's neutrons are posts that keep the proton disks from turning, and "they could not
  resist turning except by mechanical means".

The first is a field torque, and the engine already has it in each body's measured torque; tc73 put
photon-carried spin at 100–1000× too small against L_s. The second is a contact torque, and the
harness cannot make one. Its hard contact (§15.18) is a sphere of the envelope radius. A force between
spheres runs through both centres, so it never turns either body, whatever the load.

**What the body is.** Sampling the ball of `ShellBody` (PROTON_STATES[0]) over four turns of its
slowest level gives a flat washer, not a ball:

- ball centres at r 0.347–0.688 and |z| ≤ 0.375;
- ball radius 0.125;
- so material reaches r 0.222–0.813 and |z| ≤ 0.50.

The 0.222 is the measured clear polar hole (CFM_D_BEAM). The envelope sphere (radius 1) is 0.19 larger
across the axis and 0.5 larger along it.

**Test knob `CFM_D_SHAPE=trace`** (default `sphere`, bit-identical). Module `contact_shape.rs`:

- The contact takes the trace washer scaled to the envelope's reach. Every contact distance the harness
  has used stays the same: 2 coaxial, 2 side by side.
- It keeps the trace's flat faces and hole: r_in 0.273, r_out 1, half-height 1, edges rounded 0.154.
  All of these come from the trace; none is chosen.
- The contact is found by sampling each core's boundary against the other's signed distance. It is
  resolved like §15.18 (mass-weighted push, elastic normal bounce), but the impulse acts at the contact
  point, so it adds r × J to each body's L. The normal velocity there includes the bodies' tumble. The
  axial part of the turn is dropped by the spin update, so the contact has no friction about the axis.
- The log line adds `contact R A`: the contact's torque, split like the tilt split.

The shape scaling is a choice. Bringing bodies to the trace's own touching distance (1.0 coaxial)
would break two engine assumptions: `body_of` gives a photon to the first envelope that contains it, so
envelopes must not overlap, and EjectSurface releases photons at the envelope.

Unit tests (`contact_shape::tests`):
- the trace washer's extent matches the numbers above;
- the contact distances are kept;
- a body tilted 5° bears on its low rim and is turned back;
- an off-axis post carries a disk.

24/24 DSMC gates pass (2026-12-20 14:12, on this code).

**Runs.**
- ISABELLE (queue75): q74_f repeated (paxis control), seeds 1 and 49344, 2400 tu.
- ESTELLE: q75_a, free n-p-n, aim 1 → edge −1, no neutron rule, `CFM_D_SHAPE=trace`, seed 49344,
  1200 tu. q75_b: the same with seed 1.
- ISABELLE, after the repeats: He4 as Mathis's sandwich (stack.html, deut.pdf). Protons sit hole to hole
  at z ±2 and spin the same way. The neutron posts sit at x ±1 with antiparallel axes. Three runs:
  q75_alpha_a frozen; q75_alpha_b free with `SHAPE=trace`; q75_alpha_c free with sphere contact, as a
  control. Under the washer the posts bear the proton faces about 0.5 off the axis. In the old layout
  (protons at z ±1.9) nothing touched.

**Results: n–p–n.** Angles are the largest value in any log window up to 800 tu, in degrees, from the logged
positions and axes. "Line" runs from the lower to the upper neutron. "Open" is the time after which a gap
stays above 2.3.

| run | contact, neutron rule | seed | line tilt | proton vs line | neutrons vs proton | open (tu) |
|---|---|---|---|---|---|---|
| q73_b | sphere, none | 49344 | 24.6 | 21.7 | 19.9 | 701 |
| q73_a | sphere, none | 1 | 16.7 | 16.4 | 18.7 | 691 |
| q75_49344 (= q74_f, run on) | sphere, paxis | 49344 | 1.9 | 3.2 | 2.9 | 1122 |
| q75_1 | sphere, paxis | 1 | 10.4 | 5.0 | 3.7 | 1132 |
| q75_a | washer, none | 49344 | 1.8 | 1.6 | 2.9 | 1162 |
| q75_b | washer, none | 1 | 1.5 | 2.6 | 4.0 | 1052 |

- **With the washer contact and no neutron rule, the chain lasts as long as with the copied-axis control:**
  ~1050–1160 tu against ~1120–1130, and ~700 with the sphere. Both seeds agree.
- **Neither holds.** After ~900 tu the proton's axis leaves the line (8–26° by 1200 tu) and the gaps open.
  The 2400 tu paxis runs ended at 1533 and 1603 tu, with the bodies apart.
- q75_49344 repeats q74_f exactly up to 1200 tu, so it extends that run and is not another seed.
- **How the washer helps is not shown.** Contact is rare (torque in 26 of 119 log windows, both seeds) and
  its kicks are large, but their sums have no steady sign. The righting part to 1000 tu (lower neutron /
  proton / upper neutron) is +6084 / +1778 / −587 for seed 49344 and +6326 / −7907 / +2806 for seed 1.
  So the data do not show that the contact rights the bodies, only that the chain with it lasts longer.

**Results: He4.** One seed (49344). Frozen force per body, + = toward the centre:

| layout | protons | neutrons |
|---|---|---|
| sandwich: protons z ±2, neutron posts x ±1 (q75_alpha_a) | −1304 / −1289 | +623 / +632 |
| inverse: neutrons z ±2, proton posts x ±1 (q75_alpha_d) | −1654 / −1665 | −162 / −131 |
| **chain n–p–p–n: z −3, −1, +1, +3 (q75_alpha_e)** | **+2305 / +2251** | −86 / −73 |

- **The sandwich comes apart at once.** Free, the protons leave along ±z (4.6 out at 170 tu) while the
  neutrons stay side by side at 2.00. Washer (q75_alpha_b) and sphere (q75_alpha_c) give the same motion:
  p–p 8.05 and 8.08 at 150 tu. The protons leave the posts, so the contact shape cannot matter.
- **The inverse layout is no better.** Every body in it is pushed outward. It was only run frozen.
- **What pushes the protons** (push by source, one proton, pair minus alone):

| source | sandwich, body 0 | inverse, body 1 |
|---|---|---|
| photons from the two neutrons | −861 | −1192 |
| photons from the other proton | −47 | −316 |
| ambient (shadowing) | −582 | −95 |
| own emission + recoil | +186 | −51 |
| total | −1304 | −1654 |

  The neutrons' photons are the largest part in both. The sandwich neutrons are held together by ambient
  shadowing (+538 of the +623 on n1), not by the protons (+29).
- **Reading note.** `toward neighbours` on the `screen body` line is the body's total force projected on
  the direction to each neighbour. It does not say which neighbour causes it; use the push-by-source table.
- **The chain is the first of the three that presses the protons in.** On the lower proton the +2306 is:
  neutrons' photons +1584 (its own neutron's beam alone +1685), ambient shadowing +878, own emission +275,
  the other proton −28, recoil −403. Each end neutron is pushed out weakly (−86 / −73), so the ends are
  not held. Tilt torques are ≤ 9.
- **One reading fits all three:** a neutron pushes the proton beside it away. In the chain the neutrons
  are outside, so that push drives the protons together; in the other two layouts it drives them out.
  The funnel makes this push strong even close to in line: −1392 for a p–n pair with the proton tilted 5°
  (§15.72), against −150 / −36 with the lane alone (§15.69).
- Under the older settings the same chain failed on every body (p −1141 / −950), so this result depends
  on the present settings (lane, funnel aim 1 → edge −1, masspath mix, averaged maze).
- **Limits.** One seed, frozen, on the line. Sideways slip, tilt and the loss of the end neutrons can only
  show in a free run. These layouts also keep the envelope spacing (2), not the trace's own touching
  distance.

**Free n–p–p–n (q75_f, 2026-12-21, ESTELLE).** Same chain as q75_alpha_e, free, washer contact, no
neutron rule, seed 49344, MASS 7e6, INERTIA 2.8e6, LSPIN 8.75e5. Script reference/tc75/q75f.sh.

| t (tu) | gaps n1–p1 / p1–p2 / p2–n2 | force in (z) p1 / p2 | max sideways |
|---|---|---|---|
| 100 | 2.01 / 2.01 / 2.02 | +1871 / +1779 | 0.02 |
| 300 | 2.13 / 2.03 / 2.12 | +496 / +431 | 0.05 |
| 501 | 2.09 / 2.06 / 2.35 | +898 / +399 | 0.08 |
| 701 | 2.76 / 2.12 / 2.62 | +1497 / +1336 | 0.33 |
| 869 | 3.90 / 3.39 / 2.89 | stopped | 1.4 |

- **The chain opens at ~480 tu** (last time every neighbour gap is ≤ 2.3), earlier than the free n–p–n with
  the washer (~1050–1160). The protons stay pressed together until ~700 tu; the end neutrons leave first,
  as the frozen run's weak outward push (−86 / −73) said they would, and then the chain slides sideways.
- Tilts against the line stay small (≤ 8° in the 10-step samples). This failure is the ends not being held,
  not the tilt loop of §15.73.
- So n–p–p–n is not a stable alpha here either. The inward press on the protons comes from the end
  neutrons' beams, and nothing holds the neutrons in.

**Mathis on neutron strength in the alpha (deut.pdf, read 2026-12-21 via search_mathis).** The two He4
neutrons sit side by side and antiparallel between the protons; one channels the up charge and the other
the down, so each carries about half its 0.685 maximum, ~0.34 of a proton. Tritium (n–p–n on one axis) gives
two neutrons 1.37 against one proton, more than the proton can channel, so by his account it is unstable;
our free n–p–n coming apart fits that. Our present neutron takes in ~0.93 of a proton's photons (8260 vs
8908, §15.59). In the old engine (§15.36) the sandwich held free 600 tu on two seeds with `deflect` 1/3
(~0.05 of a proton) but not at 0.72 (~0.3); that engine also bound two bare protons (§15.39). Two frozen
screens of the sandwich with weaker neutrons (`CFM_D_INTAKE_N=deflect0.72` and `deflect0.3333`,
`CFM_D_PIPE=p`) were run after q75_f (q75g.sh).

**Weaker neutrons, frozen sandwich (q75_alpha_g/h, seed 49344).** Force per body, + = toward the centre;
neutron intake = the neutrons' captures per unit time over the protons'.

| run | neutron intake | neutron / proton intake | protons | neutrons |
|---|---|---|---|---|
| q75_alpha_a, full neutron, PIPE=pn | ball | 7960 / 8300 = 0.96 | −1304 / −1289 | +623 / +632 |
| q75_alpha_g, PIPE=p | deflect 0.72 | 7320 / 7900 = 0.93 | −587 / −582 | +1004 / +997 |
| **q75_alpha_h, PIPE=p** | **deflect 1/3** | **1205 / 7580 = 0.16** | **+128 / +133** | **+555 / +534** |

- **With near-inert neutrons every body in Mathis's sandwich is pressed inward**, the first He4 layout to
  do so here. Tilt torques are ≤ 5 on every body (q75_alpha_a: 65 and 90).
- What changes on the protons (body 0, pair minus alone): the ambient entries now push it in (+196 N, +96 S;
  in g they were +168 / −229), and the neutrons' photons push it out far less (−101, against −621 in g). The neutrons are held by
  ambient shadowing (+461 / +536 on n1).
- **The old-engine mapping does not carry over.** deflect 0.72 here still takes in 0.93 of a proton's
  photons, so g is not a weaker neutron; its smaller push on the protons than a's (−587 vs −1304) comes
  mostly from turning the lane and funnel off on the neutrons (PIPE=p). Mathis's ~0.34 lies between
  g (0.93) and h (0.16); an opening between 1/3 and 0.72 has not been run.

**Free sandwich with near-inert neutrons (q75_alpha_i, q75h.sh).** As q75_alpha_h, free, washer contact,
MASS 7e6, INERTIA 2.8e6, LSPIN 8.75e5, 8000 steps (480 tu), seed 49344. It did not come apart in 480 tu
(the full-strength sandwich had its protons 4.6 out by 170 tu), but it is loosening:

| t (tu) | p–p | n–n | p0–n1 / p0–n2 / n1–p3 / n2–p3 | neutron pair turned about z | pair tilt (z of n1 / n2) |
|---|---|---|---|---|---|
| 0 | 4.00 | 2.00 | 2.24 / 2.24 / 2.24 / 2.24 | 0° | 0 / 0 |
| 120 | 4.02 | 2.00 | 2.25 / 2.26 / 2.25 / 2.24 | 5° | −0.01 / +0.01 |
| 240 | 4.06 | 2.00 | 2.25 / 2.28 / 2.24 / 2.28 | 24° | −0.02 / +0.02 |
| 360 | 4.17 | 2.02 | 2.26 / 2.42 / 2.28 / 2.31 | 54° | −0.04 / +0.07 |
| 471 | 4.48 | 2.07 | 2.26 / 2.73 / 2.56 / 2.29 | 90° | −0.16 / +0.20 |

- **The neutron pair turns about the proton axis, faster and faster** (~0.1°/tu at first, ~0.35°/tu at the
  end). The frozen screen already showed the drive: cluster torque about z, orbital −235.
- **As it turns, the pair tips** (n1 down, n2 up, ~10° by 470 tu), so two of the four p–n contacts open
  (p0–n2 2.73, n1–p3 2.56), and the protons drift apart (p–p 4.00 → 4.48, speeding up after ~300 tu).
- The protons' axes stay within ~5° of z. The inward push on the protons falls from ~+135 to ~+70; the
  neutrons get opposite z pushes late on (n1 −279, n2 +246), the force tipping the pair.
- So the weak-neutron sandwich is the best He4 so far (still together at 480 tu, every body pressed in at
  the start), but it is not stable: the turning pair tips and loosens it. One seed, one strength (0.16).

Scaling note (user, 2026-12-21): heavy atoms are stacks of alphas bound to other stacks that swing in a
carousel. A chain whose end neutrons push hard on whatever their beams hit would set neutron against
neutron at every stack joint, so even a held n–p–p–n may not stack. A sandwich has protons on its outer
faces, hole outward, which is the face Mathis stacks.

**Mathis on the spinning alpha (read 2026-12-21).** oxygen.pdf: the two alpha protons spin the same way
(as in our layout); opposite spins would pull charge in "and blast the two neutrons out". The neutrons are
posts that keep the protons from turning, and alphas spin when stacked (so a turning neutron pair may be
the alpha spinning, not a fault). stack.html: two posts are enough only because the proton disks spin and
cannot warp; the neutrons sit across the main charge line, feel little of it, and resist turning by their
own angular momentum. wig.pdf: in He3 the single neutron is held between the protons by charge pressure
from both sides.

**Queued (q75i.sh, ESTELLE, started 19:56, seed 49344, layout of q75_alpha_h unless stated):**
j frozen, opening 0.5 (aiming at the ~0.34 intake); k frozen, opening 1/3 with the neutron pair tipped
10° about y (is the tip restoring?); l frozen, opening 1/3 with the neutron axes swapped (does the
orbital torque about z reverse?); m free, opening 0.5, washer, 480 tu.

**Results of q75i (2026-12-22).** Frozen, + = toward the centre; "z couple" = the z forces on n1 (at +x)
and n2 (at −x), which tip the pair about y.

| run | neutron / proton intake | protons | neutrons | z couple n1 / n2 | orbital torque about z |
|---|---|---|---|---|---|
| q75_alpha_h, opening 1/3 | 0.16 | +128 / +133 | +555 / +534 | −63 / +85 | −235 |
| q75_alpha_k, 1/3, pair tipped 10° | 0.16 | +130 / +129 | +526 / +512 | −68 / +91 | −169 |
| q75_alpha_l, 1/3, neutron axes swapped | 0.16 | +118 / +110 | +642 / +659 | −111 / +166 | −220 |
| **q75_alpha_j, opening 0.5** | **0.37** | **+11 / +22** | **+617 / +632** | **+1 / +13** | −228 |

- **Opening 0.5 gives an intake of 0.37 of a proton**, close to Mathis's ~0.34. Every body is still pressed
  inward, though the protons only just (+11 / +22).
- **The tipping couple belongs to the 1/3 setting.** At 1/3 it is there with no tip (h) and the same with
  a 10° tip (k), so it is neither restoring nor growing with the tip: a steady drive. Swapping the neutron
  axes (l) does not reverse it. At 0.5 it is almost gone.
- **The orbital torque that turns the pair is the same in every run (−170..−235)** and does not reverse
  when the neutron axes are swapped, so the neutrons' own spins do not drive it. Next check: flip the
  protons (q75_alpha_n).

**Free, opening 0.5 (q75_alpha_m, seed 49344, 480 tu), against q75_alpha_i (1/3):**

| t (tu) | p–p, 0.5 / 1/3 | pair turned, 0.5 / 1/3 | pair tilt (z of n1 / n2), 0.5 | largest p–n gap, 0.5 / 1/3 |
|---|---|---|---|---|
| 120 | 4.01 / 4.02 | 6° / 5° | −0.00 / −0.00 | 2.25 / 2.26 |
| 240 | 4.02 / 4.06 | 26° / 24° | −0.00 / +0.00 | 2.27 / 2.28 |
| 360 | 4.03 / 4.17 | 58° / 54° | +0.00 / +0.01 | 2.31 / 2.42 |
| 471 | 4.10 / 4.48 | 95° / 90° | −0.03 / +0.03 | 2.35 / 2.73 |

- At Mathis's strength the pair turns at the same rate, but it hardly tips (±0.03 against ±0.16/0.20) and
  the protons part far more slowly (+0.10 against +0.48 in 470 tu). The best He4 so far.
- It is still loosening, faster late on (p–p +0.01 by 240, +0.10 by 470), and the pair has slid ~0.05 in y,
  so one side's p–n contacts open (2.31 / 2.35).

**Queued (q75j.sh, started 2026-12-22 03:03):** n frozen at 0.5 with both protons flipped to −z (does the
orbital torque reverse?); o free at 0.5, seed 1, 480 tu; p free at 0.5, seed 49344, 1200 tu.

**Results of q75j (2026-12-22, opening 0.5 = intake 0.37).**
- **Protons flipped to −z (q75_alpha_n, frozen):** orbital torque about z +36 (with +z protons −228),
  bodies' own −42, total −6. So the turning drive comes from the protons, but flipping them does not
  reverse it; it almost cancels. Flipping also changes which pole faces the centre, so this is not a
  mirror. Protons +43 / +10, neutrons +603 / +617, z couple +58 / −51.
- **Seed 1, free (q75_alpha_o), 480 tu:** the same pattern, a little looser: pair turned ~135°,
  tip ±0.06, p–p 4.20 (seed 49344: 4.10), the lower proton slid ~0.27 in x by 400 tu.
- **Long run, seed 49344 (q75_alpha_p):** identical to q75_alpha_m up to 470 tu. Then the pair tips and
  the sandwich comes apart:

| t (tu) | p–p | pair turned | tip (z of n1 / n2) |
|---|---|---|---|
| 440 | 4.07 | 84° | −0.01 / +0.01 |
| 501 | 4.17 | 107° | −0.04 / +0.05 |
| 561 | 4.35 | 133° | −0.14 / +0.14 |
| 641 | 4.79 | 174° | −0.36 / +0.36 |
| 801 | 6.15 | 243° | −1.04 / +1.03 |
| 1112 | stopped | | |

  The tip grows by about e every ~50–85 tu once it starts, and the protons ride apart on the leaning posts.
  So at Mathis's strength the sandwich lasts ~450–500 tu, longer than at 1/3 but not stable.
- **Queued (q75k.sh, 08:10):** what sets off the tip? q frozen with the pair turned 90° (as at ~450 tu);
  r frozen with the pair along x and the protons at z ±2.12 (p–p 4.24, as at ~520 tu).

**Results of q75k (2026-12-22, frozen, opening 0.5).**

| run | protons | neutrons | z couple n1 / n2 | orbital torque about z |
|---|---|---|---|---|
| q75_alpha_j, pair along x, p–p 4.00 | +11 / +22 | +617 / +632 | +1 / +13 | −228 |
| q75_alpha_q, pair along y (turned 90°) | +31 / +16 | +602 / +684 | +53 / −54 | −14 |
| q75_alpha_r, pair along x, p–p 4.24 | **−16 / −12** | +560 / +591 | +4 / +45 | −156 |

- **The protons sit in an almost flat well.** At 4.00 they are only just held (+11..+31); moved apart to
  4.24 they are pushed out. That is why the free sandwich drifts open, and once the gap is wider the posts
  have room to lean.
- **The forces depend on which way the pair points** (z couple ±54 along y, ~0 along x; orbital torque
  −228 along x, −14 along y). The protons' field is not quite symmetric about their axis, so a turning
  pair meets a changing push. Frozen, the couple along y tips n1 up, while in the free run n1 went down
  as the pair passed 90°, so the static couple alone does not explain the lean.

Files: reference/tc75 (q75_*, q75e_a..c.sh, q75f.sh, q75g.sh, q75h.sh, q75i.sh, q75j.sh, q75k.sh), scripts/isabelle/queue75.

### 15.76 tc76: a gear contact (2026-12-22, ESTELLE)

**Why.** Mathis's collisions are edge-to-edge "gear" interactions with the force at the tangent of the
contact point (neut2, halbach, uran; memory reference_collision_mechanics). Our washer contact (§15.75)
only pushes along the normal, so a spinning proton face slides over the neutron posts without gripping.
In the free sandwich at Mathis's neutron strength (§15.75, q75_alpha_p) the posts lean and the protons
ride apart after ~470 tu.

**Knob (off by default):** `CFM_D_GEAR = mu` in report_deuteron, with `CFM_D_SHAPE=trace`,
`CFM_D_INERTIA > 0` and `CFM_D_LSPIN > 0`. Whenever the washer contact gives a normal impulse j_n, it also
gives a tangential impulse against the surface slip, |j_t| = min(mu |j_n|, the impulse that stops the
slip). The slip is the difference of the two surface velocities at the contact point, each
v + (w_tumble + a L_s / I) x r, so a body's own spin counts (rate L_s / I = 0.3125 rad/tu with the usual
LSPIN 8.75e5, INERTIA 2.8e6). j_t changes both bodies' velocities and angular momenta; the axial part is
then reset by the spin update as before (spins stay driven, so a spinning face can keep dragging).
Log: `gear F (x,y,z)` per body per unit time and its torque about the cluster's z (`torque z`).

- Mathis's antiparallel neutron pair meshes: side by side with opposite spins their surfaces move the same
  way where they touch, so the rule gives them no grip unless the pair also turns or tumbles. Parallel
  spins would grind.
- With mu 0 nothing changes (the new code runs only for mu > 0). Smoke run (120 steps, mu 0.5) ran clean;
  gear forces of tens per unit time, mostly between the two neutrons as the pair turns.

**Runs (reference/tc76/q76.sh, ESTELLE, 10:18–14:54):** the dsmc gates on the new binary (cfm76.exe)
pass, 24/24 (gates_q76.txt). Then the free sandwich of q75_alpha_p (opening 0.5, washer, seed 49344) with
a: mu 0.5, 1200 tu and b: mu 0.2, 800 tu. Pair angle = azimuth of neutron 1 (starts at 0); tip = z of the
neutrons; proton z = the two protons' z.

| run | t (tu) | pair angle | neutron tip z | proton z | p-p | n-n |
|---|---|---|---|---|---|---|
| no gear (q75_alpha_p) | 300 | −41° | 0.00 | ∓2.01 | 4.02 | 2.00 |
| | 450 | −87° | ∓0.02 | ∓2.04 | 4.08 | 2.01 |
| | 800 | −243° | ∓1.04 | ∓3.08 | 6.15 | 3.83 |
| | 1100 | −304° | ∓2.6 | ∓4.6 | 9.23 | 8.82 |
| b: mu 0.2 | 300 | −7° | ∓0.02 | ∓2.04 | 4.07 | 2.00 |
| | 600 | −37° | ∓0.09 | ∓2.10 | 4.20 | 2.01 |
| | 790 | −73° | ∓0.33 | ∓2.38 | 4.76 | 2.12 |
| a: mu 0.5 | 300 | −3° | 0.00 | ∓2.03 | 4.05 | 2.00 |
| | 600 | −15° | ∓0.01 | ∓2.03 | 4.07 | 2.01 |
| | 900 | −32° | ∓0.01 | ∓2.06 | 4.12 | 2.02 |
| | 1050 | −40° | ∓0.05 | ∓2.06 | 4.14 | 2.01 |
| | 1190 | −51° | ∓0.04 | ∓2.14 | 4.32 | 2.02 |

- **The gear slows the pair's turn, and at this seed the sandwich holds longer (not at seed 1, see the
  correction below).** With mu 0.5 the neutron pair turns
  about 50° in 1190 tu, against about 90° in 450 tu without the gear. The neutrons stay flat
  (tip ≤ 0.05), and p-p stays at 4.0–4.15 until ~1050 tu. Without the gear p-p is 9.2 at 1100. mu 0.2 is
  in between: it is coming apart by 600–790 tu, about 150–200 tu later than with no gear.
- **What the gear does.** The gear force acts mostly between the two neutrons: tens to ~150 per unit time,
  sideways, in 84 of 119 intervals at mu 0.5 and 74 of 79 at mu 0.2. A proton face grips a neutron only now and then (18 of 119 intervals at
  mu 0.5, 29 of 79 at mu 0.2), always sideways. Its torque about z on the orbital motion
  averages +220..+290 (mu 0.5) and +195 (mu 0.2). That is against the proton-driven turning drive of
  −170..−235 measured in §15.75. The impulse pair is internal, so the cluster's total angular momentum
  does not change. The gear takes the pair's orbital turn and puts it into the neutrons' own tumble at the
  contact.
- **mu 0.5 still drifts.** Over 1190 tu the protons move off the axis sideways (p1 x −0.27, p2 +0.20), the
  four p-n gaps become unequal (2.30–2.49), and p-p rises 4.14 → 4.32 in the last 150 tu. The run ended
  before it either settled or came apart. The pair was then at only ~45°, so this late opening is not the
  past-90° tipping of the run without the gear. A likely cause, tested and refuted below: the proton grips grow late
  in the mu 0.5 run. Before 500 tu they are below ~75; at 581, 882, 1072 and 1082 tu they are 300–480.
  They point the way the protons drift: proton 1 is pushed toward −x−y and drifts to −x, and proton 2 is
  pushed toward +x and drifts to +x. So the spinning proton faces may be dragging themselves sideways off
  the neutron posts.
- One seed and one run for each mu. mu has no Mathis value yet; 0.5 and 0.2 are test values.

**Proton-grip test (reference/tc76/q76c.sh, ESTELLE 15:03–18:11, gates 24/24 again).** New knob
`CFM_D_GEAR_PAIRS = all (default) | nn`: with nn only neutron-neutron contacts grip, and a proton contact
stays frictionless. q76_c = q76_a with mu 0.5 and GEAR_PAIRS=nn. The header confirms `gear pairs: nn`.
No proton grip occurs in any of the 119 intervals.

| t (tu) | pair angle a / c | proton z a / c | p-p a / c | protons' sideways offset a / c |
|---|---|---|---|---|
| 300 | −3° / −6° | ∓2.03 / −2.03, +2.04 | 4.05 / 4.07 | ≤0.05 / ≤0.06 |
| 600 | −15° / −19° | ∓2.03 / −2.10, +2.05 | 4.07 / 4.16 | ≤0.13 / ≤0.17 |
| 900 | −32° / −30° | ∓2.06 / −2.24, +2.10 | 4.12 / 4.35 | ≤0.16 / ≤0.14 |
| 1190 | −51° / −45° | −2.14, +2.15 / −2.81, +2.52 | 4.32 / 5.34 | ≤0.27 / ≤0.13 |

- **The guess above is not supported (one seed; see the correction below).** Without the proton grip this
  run opens sooner, not later. p-p is
  4.16 at 600 tu, 4.54 at 1000 and 5.34 at 1190, against 4.07, 4.15 and 4.32 with full grip. So the proton
  faces gripping the neutrons help hold the protons in. They are not what pushes them off.
- The neutron-neutron gear does the same job as before. It brakes the pair's turn about as much (torque z
  +240..+336, pair angle −45° at 1190), and its share of intervals is unchanged (92 of 119).
- The sideways drift is there without the proton grip too (up to 0.17 by 600 tu). What opens run c is
  along the axis. Proton 1 (bottom) leaves first (p1-n 2.85/3.42 at 1190). The neutron pair rides up
  (its centre at z +0.15) and tips (n1 −0.20, n2 +0.49).
- What drives the late loosening in run a is still open. One seed.

**User idea (2026-12-23): the alpha's recycling bubble and a through-charge helix.** An alpha should
hold a charge-pause bubble stronger than a single proton's and feed charge back through both protons'
axes. Northbound charge would pass through neutron 1 while circling the disk, and southbound charge would
be drawn to neutron 2 on the other side: a helix. Mathis: each He4 neutron channels one direction (deut.pdf).
Charge must move on through the alpha, or it is trapped and the neutrons are blown out (oxygen.pdf).
Charge entering near the centre of the hole passes through; charge entering off centre or at an angle goes
to the equatorial whirlpool (salt.pdf). The model now aims piped charge straight down the axis, and the
neutrons sit 1 unit off it.

- **Do the neutrons split the directions now? No.** From the frozen sandwich q75_alpha_j (opening 0.5),
  the per-source captures are about even. Neutron 1 takes 2239 from the lower proton and 2250 from the
  upper; neutron 2 takes 2287 and 2224. The entries through the lower vs the upper half are also even
  (n1 11551 / 11670, n2 11685 / 11566 per unit time). So both neutrons take both directions equally, which
  is not the one-direction-each picture. Entry half is a stand-in for travel direction; ambient photons
  arrive from all sides.
- **Bubble map:** run on ISABELLE, results below.

**ISABELLE queue (scripts/isabelle/queue76, 2026-12-23 00:05-02:53, binary cfm76b.exe).** Outputs in
reference/tc76. Time at which p-p passes 4.2, for every free sandwich at opening 0.5:

| run | seed 49344 | seed 1 |
|---|---|---|
| no gear | 521 (q75_alpha_p) | ~471, run ended at 4.198 (q75_alpha_o) |
| mu 0.2 | 611 (q76_b) | - |
| mu 0.5, n-n grip only | 721 (q76_c) | - |
| mu 0.5 | 1112 (q76_a) | **271 (q76_e)** |

- **Correction: the gear is not shown to hold the sandwich.** At seed 1 mu 0.5 opens sooner than no gear
  (p-p 4.87 vs 4.15 at 450 tu). It tips from ~100-150 tu (n1 z +0.05 at 200, +0.42 at 450) and is stopped
  at 803 tu. The same setup gives 1112 and 271 tu at two seeds, so the order of the single-seed runs a, b, c
  is inside the scatter. That includes the proton-grip test: "the proton grip helps" is not shown either.
- **What does repeat:** the gear brakes the pair's turn at both seeds (seed 1 at 450 tu: -16 deg with the
  gear, -122 deg without). Braking the turn does not by itself stop the tip.
- **Correction: the edge of the proton well at 4.1-4.2 is not shown.** The frozen sandwich at p-p 4.00 gave
  inward +11/+22 (q75_alpha_j, 100 tu); this repeat gives -18/+51 (q76_f, 200 tu). The -16/-12 at p-p 4.24
  (q75_alpha_r) lies in that spread. The protons are held by about nothing at either distance.
- **No slip (q76_d, mu 1000): blown apart at once.** p-p 5.93 at 10 tu, stopped at 26 tu. The spins are
  driven (reset every step, never slowed by the contact), so an uncapped grip acts as a motor. With the
  protons parallel and the neutrons antiparallel, the touching faces cannot all mesh. So this run says
  nothing about Mathis's meshing gears; that needs spins that can give way.

**Bubble map (q76_f, frozen, 166 snapshots).** Net radial speed in 1/1000 c by latitude band, + = out:

| R | 0-15 | 15-30 | 30-50 | 50-70 | 70-90 (poles) |
|---|---|---|---|---|---|
| 2.5-3.0 | -9 | -7 | +17 | +36 | -127 |
| 3.0-3.5 | -5 | -1 | +16 | +4 | -64 |
| 3.5-4.0 | -2 | +1 | +10 | -2 | -34 |
| 4.0-4.5 | -1 | +2 | +5 | -3 | -19 |
| 4.5-5.0 | 0 | +1 | +3 | -2 | -11 |

- **There is a recycling flow, but it is each proton's own.** Charge goes in at the outer poles and comes
  out beside the protons (r 1-2, |z| 1.5-2.5, v_r +0.075). Each proton also draws from the inside: for r < 1
  the flow runs away from the middle toward both protons (v_z -0.10 below, +0.11 above). So there are two
  proton cells back to back, not one bubble around the alpha.
- **No net through-charge.** v_z is 0 at the mid plane, and only 1-3% of the photons near one proton were
  last sent out by the other. Swirl is at most 0.6% of c anywhere in these bins: no helix. (The map averages
  round the axis, so swirls round the two neutrons separately would not show.)
- **The box does not visibly cut it.** The polar inflow falls about as R^-4.6 and is ~1% at the map's edge.
  The boundary sits at 6, so an effect of it is not excluded. No sharp turn-back radius shows.
- Not compared with a lone proton at the same settings.

### 15.77 tc77: relay channel, one direction per neutron (2026-12-23)

The user's helix idea (§15.76): northbound charge passes through neutron 1, southbound through neutron 2.
The bubble map (q76_f) showed no net through-charge between the protons, so the channel has to be put in.

**Knob (off by default):** `CFM_D_RELAY = split | any | off` (`RoughParams::relay`), with `CFM_D_PIPE=p` and
`CFM_D_PIPE_LANE=1`. A piped photon that leaves a proton by its far pole turns to a neutron's near pole,
runs down that neutron's hole, turns to the next proton's near pole and runs out through that proton.
- `split`: only a neutron whose spin axis points along the travel takes it. `any` (control): either neutron.
- `CFM_D_RELAY_REACH` (1.6 radii): longest hand-off, pole to pole.
- `CFM_D_RELAY_RECOIL = giver | receiver`: which body takes the turn when a photon is handed on. giver
  follows the pipe and funnel convention (the body whose channel the photon is in takes the change).
- Counts per unit time, up/down: hand-offs, neutron passes, arrivals. New gate `relay_splits_directions`.

**What is imposed.** The hand-off is a rule, not something the photons do by themselves, and relayed
photons collide with nothing on the way (protected lane). The path turns at the poles and goes up one side
and down the other. It does not twist round the axis yet, so it is a loop, not a full helix.

**Expected forces, written before the runs.** With giver recoil and photon momentum p, each relayed photon
gives each proton +p inward and each neutron it passes 2p outward; the sideways parts of the two streams
cancel. So the channel acts like a stretched string: it pulls the protons in and pushes the neutrons out.
With receiver recoil the turns cancel in pairs and the net force is about zero. **So an inward pull on the
protons here follows from the recoil rule and is not evidence for the idea.** What the runs can test is
whether the pull is big enough next to the other forces, whether the neutrons stay, and whether the free
sandwich lives longer at several seeds. The one-direction rule itself is tested by split against any.

**Runs** (binary cfm77.exe; He4 sandwich, opening 0.5, no gear; frozen 200 tu, free 1200 tu):

| run | machine | setup |
|---|---|---|
| 1a | ISABELLE | frozen, split, seed 49344, bubble map |
| 3b / e | ISABELLE / ESTELLE | frozen, seed 1: split / off |
| 4f | ISABELLE | frozen, split, p-p 4.24 |
| 5d | ISABELLE | frozen, split, receiver recoil |
| c | ESTELLE | frozen, any |
| g | ESTELLE | free, split, seed 49344 (off: q75_alpha_p) |
| 2h / i | ISABELLE / ESTELLE | free, seed 1: split / off |
| 7k / 6j | ISABELLE | free, seed 2: split / off |

Gates 25/25 (reference/tc77/gates_q77_1.txt, _2.txt). With the relay off, a short frozen run (cfm76b vs
cfm77) prints the same output line for line.

Short frozen trial (6 tu, plumbing check only, the channel is still filling): 222 hand-offs per unit time at
each proton, neutron 1 passes only upward photons and neutron 2 only downward. Proton force, inward: relay
off -19/-86, giver +348/+278, receiver -22/-68, as expected above. Neutrons, inward: +521/+534 off,
+453/+427 giver, +827/+798 receiver. The receiver case was expected to match off and does not (+300). A
likely reason: relayed photons no longer strike the neutrons from the protons' side, a push of about 300
outward in q75_alpha_j. The tilt torque of ~115 on every body (giver) comes from hand-offs
running ahead of arrivals in this window; the 200 tu runs show what is left of it.

**Results (2026-12-23).** Tables from `reference/tc77/compare_free.py` and `whole.py`.

Frozen, 200 tu, force inward (p0 / p3, n1 / n2):

| run | protons | neutrons | tilt torque |
|---|---|---|---|
| off, seed 1 (e) | +11 / +8 | +581 / +607 | 1..12 |
| split, seed 49344 (1a) | +316 / +392 | +474 / +452 | 8..15 |
| split, seed 1 (3b) | +336 / +349 | +409 / +403 | 10..27 |
| any, seed 49344 (c) | +351 / +363 | +410 / +407 | 4..20 |
| split, p-p 4.24 (4f) | +226 / +312 | +374 / +386 | 10..15 |
| split, receiver recoil (5d) | -65 / +10 | +871 / +851 | **169..194** |

- The channel carries ~205 photons per unit time each way (all neutron captures together: ~7600), with ~100% arrival.
- The pull on the protons (~+340) is the recoil rule: giver minus receiver is ~+380 per proton.
- **One direction per neutron makes no difference to the frozen forces:** split and any agree within the
  scatter (~±50). `any` was not run free.
- Receiver recoil gives no pull and a steady tilt torque of ~180 on every body.
- Bubble map (1a against q76_f): almost unchanged. Swirl stays under 0.6%, the mix of photon origins moves by
  0.03 at most. Relaying ~5% of the captures does not make an alpha-wide bubble.

Free, no gear. "Whole" ends at the first of p-p > 4.2, n-n > 2.2, any p-n > 2.6 (touching: 4, 2, 2.24):

| seed | off | split | how split ends |
|---|---|---|---|
| 49344 | 521 | 541 | neutron pair slides off the proton line, then p-p opens (4.2 at 631) |
| 1 | 471 | 431 | one neutron leaves sideways, the other stays between the protons to ~880 (p-p 4.0-4.1) |
| 2 | 200 | 431 | neutron pair slides off together (centre 1.43 off at 551), p-p 4.02 |

- **The channel is not shown to make the sandwich last longer.** One seed gains a lot, one little, one loses.
  A second set of limits (4.1, 2.1, 2.45) gives the same: 471/431, 421/381, 150/381.
- **What repeats at all three seeds:** the protons stay at p-p 4.00-4.04 to 550 tu, while with the channel off
  they had opened to 4.31 / 4.51 / 7.84. The neutron pair slides off the proton line, faster at two seeds of three (pair centre
  off by 0.27 / 0.29 / 0.53 at 351 tu, off: 0.13 / 0.28 / 0.36; seed 1 is a tie there). The pull presses the protons on the
  neutrons; nothing brings the neutrons back to the middle.
- Seed 2 split, full length (1192 tu): with the pair out of the way the protons fall toward each other, p-p
  3.99 at 651, 2.27 at 952, 2.82 at 1192, the pair 3.6 off to the side. Not a sandwich any more.
- The pair still turns about the axis (-114 / -173 / +67 deg at 551; off: -129 / -177 / +119).
- Correction on method: p-p > 4.2 alone, used in §15.76, would have called seeds 1 and 2 unbroken.

**Next question:** the missing piece is a sideways force that recentres the neutron pair, the same gap as
in the free n-p-n (§15.69-15.73). Frozen test: shift the pair 0.3 off the proton line, channel off / split,
and read the sideways force.
Queued on ISABELLE (seed 49344, 200 tu): q77_8l / 8m shift along the pair (x), off / split; 8n / 8o shift
across it (y), off / split. A sideways force on the pair pointing back to the line (-x, -y) = recentring.

**Sideways test (frozen, 200 tu, seeds 49344 / 1).** Neutron pair shifted 0.3 off the proton line (the
run splits it: protons -0.15, pair +0.15). Force = sum on the pair minus sum on the protons, in the shift direction;
negative = back to the line. The same number in the centred runs is the scatter. `reference/tc77/sideways.py`.

| shift | off | split | split minus off | centred off (76f / 77e) | centred split (1a / 3b) |
|---|---|---|---|---|---|
| along the pair (x), 8l 8m 9p 9q | -128 / -122 | -77 / -83 | +51 / +39 | +18 / +95 | -6 / +19 |
| across the pair (y), 8n 8o 9r 9s | -211 / -310 | +161 / +71 | **+372 / +381** | -33 / +65 | -8 / -58 |

- **Channel off: a pull back to the line in both directions at both seeds** (~-125 along, ~-260 across, at 0.3).
- **The channel adds ~+375 outward across the pair, at both seeds**, cancelling that pull. The net is
  outward at both (+161, +71), but +71 alone is within the scatter. Along the pair the change is small.
- Likely cause: a photon handed sideways from one body to the next pushes the two apart, so the hand-off
  works against recentring. It fits the slide in the free runs; not tested separately.
- Shift along the pair tilts both protons (torque 108..150, near poles away from the pair) with or without the
  channel. Across the pair the channel does the same (73..97; off 22..56).
- **So the channel trades one failure for another:** off, the pair is recentred but nothing holds the protons
  in; on, the protons are pressed in (~+340) but the recentring is lost. If both parts scale with
  the photons relayed, a channel at about half strength keeps an inward pull (~+170) and some recentring
  (~-70 across, ~-100 along).

**Half strength.** `CFM_D_RELAY_FRAC` (default 1) = share of the photons that could be handed on that are.
The gate `relay_splits_directions` checks 0.5 gives about half the hand-offs (828 of 1736) and that 1 gives the same
counts as before. 25/25 gates (gates_q77b_1.txt, _2.txt; binary cfm77b.exe). Queued on ISABELLE 2026-12-24, all split at
0.5: q77_a1 / a2 frozen, pair shifted 0.3 across, seeds 49344 / 1; a3 / a4 / a5 free 1200 tu, seeds
49344 / 1 / 2. Expected before the runs: protons ~+170 inward, pair ~-70 across. Counts as a gain only if
"whole" (whole.py) beats both off (521 / 471 / 200) and full strength (541 / 431 / 431) at all three seeds.

**Half strength, results (2026-12-24).**

| "whole" until (tu) | seed 49344 | seed 1 | seed 2 |
|---|---|---|---|
| off | 521 | 471 | 200 |
| full | 541 | 431 | 431 |
| half (a3 / a4 / a5) | 541 | 431 | 421 |

- Forces went as expected: protons +183 / +243 and +207 / +207 inward, pair -39 / -84 across (a1 / a2;
  -84 is within the scatter, but both lie between off and full).
- **Not a gain by the test set beforehand:** no longer than full strength, and shorter than off at seed 1.
- The slide off the line is smaller at seeds 49344 and 1 (pair centre 0.13 / 0.22 at 351 tu, full 0.27 / 0.29).
  Now the two neutrons leave each other instead, while the protons stay at 4.0-4.3.

**Why the neutrons leave each other: the pair spins out** (`reference/tc77/spinout.py`). Turn rate round the axis
when n-n passes 2.05, and the inward force m w^2 r needed at that rate:

| run | rate (deg per 100 tu) | needed |
|---|---|---|
| off 49344 / 1 / 2 | 49 / 50 / 24 | 510 / 530 / 122 |
| full 49344 / 1 / 2 | 40 / 49 / 3 | 346 / 506 / 2 |
| half 49344 / 1 / 2 | 47 / 47 / 50 | 466 / 479 / 539 |

- Six of nine runs let go at 47-50 deg per 100 tu, needing 466-539. The frozen inward force on a neutron is
  400-660 (off highest, full lowest). The other three were already broken another way (p-p open or the pair
  slid off). The photon force is read from frozen runs, so the match is good to ~20%, not exact.
- The gear runs (§15.76) do not spin out: rate 3-21, or n-n never past 2.05. They fail by p-p opening.

**Next: both together.** The gear brakes the turn but leaves the protons loose; the channel holds the protons but
leaves the turn. Queued on ISABELLE (cfm77b.exe, free 1200 tu): q77_b1 / b2 / b3 half channel + `CFM_D_GEAR=0.5`,
seeds 49344 / 1 / 2; b4 gear alone, seed 2. Gear alone is whole to 1112 (76a) / 271 (76e). A gain = longer
than every other setting at all three seeds.

**Half channel + gear, results (2026-12-24).** "Whole" until (tu), `whole.py`:

| setting | seed 49344 | seed 1 | seed 2 |
|---|---|---|---|
| off | 521 | 471 | 200 |
| full channel | 541 | 431 | 431 |
| half channel | 541 | 431 | 421 |
| gear 0.5 | 1112 | 271 | 190 (b4) |
| half channel + gear 0.5 (b1 / b2 / b3) | 501 | 551 | 271 |

Not a gain: longest at seed 1 only. The gear stops the spin-out as before (8-12 deg per 100 tu). **These times are
confounded by the calibration error of §15.78; do not rank the settings by them.**

### 15.78 tc78: the self-force calibration was too short (2026-12-24)

**Found.** In the runs that open early (6j, b3, b4, 76e) the protons open by the amount the neutron pair rocks:
one neutron rises, the other sinks, and they pry the protons apart (6j at 250 tu: height difference +0.39,
p-p opening +0.41), even while the photon force presses the protons in (b3: -171). `reference/tc77/rocking.py`.

**Source.** Each run first measures each lone body's self-force and subtracts it for the whole run (user decision (b),
2026-10-01). With CALT = 100 tu the neutron's value along its axis scatters: +52.7, +88.9, +106.2, +141.8, +143.9
over five seed / PC pairs. n1 and n2 point opposite ways, so an error becomes a steady rocking force. Over 17 free
runs the rocking force in the first 200 tu falls as the measured value rises: r -0.92, slope -1.45 (a pure artefact
gives -1; only five independent calibrations). All five seed 2 runs share +52.7 and rock at +74..+115
whatever the setting.

**What this touches.**
- Lifetimes of free runs with CALT 100-150, §15.75-15.77 and probably earlier free runs: part of the seed-to-seed
  spread is this error. Differences in lifetime between seeds or between the two PCs mean little.
- Not touched: on / off pairs with the same seed on the same PC share one calibration (checked for 8l-8o, 9r / 9s), so
  the channel's +372 / +381 sideways push stands. The spin-out match (§15.77) does not use the axial value.
- Open: the neutron's sideways self-force is +36..+82 in y at all five, so it is not noise. If it belongs to the grid and not
  to the body, subtracting it turned with n2 adds a false torque to the pair's turn. (§15.64 saw a ~48 lab residual.)

**Queued on ISABELLE (scripts/isabelle/queue78):** lone neutron and proton, 500 tu in five blocks, seeds 1 / 2 / 3,
axis up and axis down (down tells grid from body). Then one fixed set of values for every run through the existing
`CFM_D_FSELF`, and the free comparisons again.

**Long calibration, result (2026-12-24, reference/tc78).** 500 tu per run, along the body's own axis:

| | s1 up | s1 down | s2 up | s2 down | s3 up | s3 down | mean |
|---|---|---|---|---|---|---|---|
| neutron | +74 | +50 | +89 | +64 | +73 | +92 | **+74 +/- 6** |
| proton | +1 | +7 | +67 | -2 | +21 | -15 | **+13 +/- 12** |

- The neutron's push follows its axis when the body is turned over, so it belongs to the body, not to the grid.
- Sideways: no mean in the lab frame or the body frame (all within 2 se), and the sign changes with the seed. The steady +y
  seen in the first five calibrations was chance. The grid worry above is closed. Mean torques are 1-4 units, treated as zero.
- Runs differ by more than their own blocks explain (proton sd 29 between runs, about 5 expected from the blocks): each run has a
  lopsided field state that lasts the whole run (as in §15.63). A single run cannot calibrate itself, however long it is.

**Correction: the rocking is not all artefact.** Adding the subtracted value back to the frozen sandwich runs
(`reference/tc78/raw_axial.py`, 19 runs, not all independent) gives the raw push on each neutron along its own axis: **+115 +/- 5**.
A lone neutron has +74. About +40 per neutron is therefore a real seesaw force inside the sandwich. In the free runs the rocking
vanishes at a subtracted value of about 110, not 74, which agrees. So the seed 2 runs (+53) were the nearest to the measured value and the
seed 49344 runs (+106, +144), which lasted longest, had the seesaw partly or fully cancelled by a reading that was too high.
Caveat: the three high 100 tu readings (+106, +142, +144) lie well above the long-run mean; long repeats at those seeds are
running on ESTELLE (`reference/tc78/q78e.sh`). With them included the lone value could be nearer 90.

**Queued on ISABELLE (scripts/isabelle/queue79), seeds 49344 / 1 / 2, proton +13, no sideways part, no torque:**
a: no gear, neutron +74 (measured); b: no gear, neutron +117 (cancels the seesaw on average: a test of the cause, not a
physical setting); c: gear 0.5, neutron +74. If b clearly outlasts a, the seesaw is what opens the sandwich.

### 15.79 tc79: free sandwich with fixed self-forces (2026-12-25)

**Read §15.82 first: the torque studied here comes largely from a field whose spins had lined up through a bug.**

**ESTELLE long calibrations (reference/tc78/q78_e1-3).** Neutron along its axis +108 (seed 49344 up), +88 (49344 down), +101
(seed 1 up; ISABELLE gave +74 for the same seed). All nine long runs: **+82 +/- 6** (was +74 from six). Against the raw +115
in the sandwich that leaves a seesaw force of about +30.

**Nine free runs, fixed self-forces (reference/tc79), whole until (tu):**

| setting | seed 49344 | seed 1 | seed 2 |
|---|---|---|---|
| a: no gear, neutron +74 | 511 | 481 | 230 |
| b: no gear, neutron +117 (seesaw cancelled on average) | 511 | 471 | 311 |
| c: gear 0.5, neutron +74 | 240 | 261 | 251 |

- **Cancelling the seesaw does not save the sandwich.** b is the same as a at two seeds and lasts 80 tu longer at seed 2.
- **The gear makes it worse** once the self-force is right: 240-261 at all three seeds. The pair no longer turns (<= 6 deg),
  the seesaw acts one way all the time, and the posts pry the protons apart (dz = p-p opening at every time). The 1112 tu
  of tc76 came from a self-force reading of +106 that hid the seesaw.
- So there are two failures: spin-out when the pair turns freely (seeds 49344 and 1: 48-54 deg per 100 tu, as in §15.77),
  seesaw when it does not turn (gear) or turns slowly (seed 2: 20-22 deg per 100 tu).

**The turning drive follows the seed.** Mean torque on the pair about z (from its turn over 300 tu, I = 1.4e7, runs without gear):
seed 49344 -160..-255, seed 1 -280..-350, seed 2 **+170..+300**. The sign and rough size are the same across all settings
without gear and both PCs; frozen runs at 49344 and 1 agree (-136..-332 and -272..-388). A drive from the protons' spin would
have one sign at every seed. The field is replaced through the domain wall in an estimated few tens of tu, so a random start
should not last. Checked and cleared: the per-cell free volume (uniform for these bodies), the draw keys (photon and step
both enter), the incoming stream (reference numpy copy of the hash, 8 windows of 4e6 ids at four seeds: no significant drift or swirl).

**Seed swap (cfm79.exe: knob off = identical to cfm77b, 25/25 gates, ISABELLE):** `CFM_D_RESEED="t:seed"` switches the random numbers mid-run and leaves the
field in place. Force changes: the random numbers cause it. Force stays: the field holds it.
Queued 2026-12-25 on ISABELLE (scripts/isabelle/queue80), frozen sandwich, 600 tu: seed 1 -> 2 at 200 tu, seed 2 -> 1 at 200 tu,
seed 1 throughout as control; then seeds 3 to 6, 200 tu each, for the spread. Frozen runs now log `orbital torque z` per body.

**Seed-swap result (2026-12-26, reference/tc80).** Torque on the pair about z (sum of both neutrons), per 50 tu, frozen:

| run | t 50 .. 200 | t 250 .. 600 |
|---|---|---|
| seed 1 throughout | -337 -329 -352 -354 | -351 -273 -324 -274 -333 -331 -338 -371 |
| seed 1, then 2 | same | -327 -315 -330 -340 -328 -354 -310 -323 |
| seed 2, then 1 | +238 +194 +272 +236 | +227 +170 +149 +33 +118 +38 -6 -4 |
| seed 49344, then 2 | -184 -236 -228 -219 | -224 -251 -295 -286 -314 -322 -288 -271 |
| seed 3 | -461 -435 -385 -373 | |
| seed 4 | -390 -387 -355 -361 | |

- **The random numbers do not set the force.** Seed 2's numbers leave seed 1's field at -330 and push nothing positive.
- **The runs drift toward one value, about -320, whatever they start from** (49344 from -184, seed 3 from -461; seed 2 is
  still on its way at 600 tu). Reading: a real torque plus a leftover from the start that takes hundreds of tu to go.
  The suspected artefact of the section above is the leftover, not the torque. What stores it for so long is not known, and
  seed 2 has no run without a swap yet, so its fall could also come from the swap.
- **Symmetry says the protons drive it.** Turning the whole arrangement by half a turn about y puts the neutron pair back on itself, so
  a pair alone can feel no net torque about z. Only the two protons' shared direction breaks that.

**All eleven seeds (first 200 tu, frozen, mean of four intervals):** 1 -343, 2 +235, 3 -414, 4 -373, 5 -345, 6 -256, 7 -115, 8 -269, 9 -6, 10 -339,
49344 -217. **Mean -222 +/- 56**, so not zero (about 4 standard errors). The seed-to-seed spread hardly shrinks in 200 tu (207 -> 186), so the
fading of the start is slow, and that everything ends near -320 rests on the three 600 tu runs so far. q81_1 (seed 2, 1200 tu) and the turned-over protons test it.

### 15.80 The free sandwich spins itself apart (2026-12-26)

**Read §15.82 first: these runs sat in a field whose spins had lined up through a bug; the drive measured here is not to be trusted.**

Turn rate of the pair in the tc79 runs without gear (deg per 100 tu): it grows evenly, about -6, -12, -18 ... at 50, 100, 150 tu, to
48-54 at seeds 49344 and 1, with no sign of levelling off, and the neutrons part there (n-n 2.02 -> 2.17). The inward push on each neutron
is 520-620, which can hold m = 7e6 at r = 1 up to sqrt(F / (m r)) = **49-54 deg per 100 tu**. A torque of 320 on I = 1.4e7 gets there in
about 380-410 tu. So the break-up at 480-511 tu is the drive winning a race with nothing slowing the spin.

Mathis, oxygen.pdf: the two protons of an alpha have to spin the same way (opposite spins would pull charge in and blast the neutrons
out), the neutrons are posts that keep the protons from turning, and the alpha as a whole spins. So the drive cannot be removed by
opposing the protons, and a spinning alpha is expected; what is missing is a limit on the spin, or a stronger hold.

Queued 2026-12-26 (scripts/isabelle/queue81, reference/tc81/q81e.sh):
- frozen, both protons turned over, seeds 1, 2, 3: by the same symmetry a real torque must reverse, to about +320;
- frozen, field mix 1/2 (seeds 1, 3) and 1/3 (seed 1): does the drive come from the 2:1 handedness of the field;
- frozen, seed 2 throughout, 1200 tu: does it reach the common value without a swap;
- free, held 900 tu before release, seeds 49344, 1, 2: do the seeds agree once the start has faded.

### 15.81 Saucers: the user's picture of the hold, and the proton's exit angle (2026-12-26)

**User idea (2026-12-26).** A proton's output is not one flat disc but two saucers bottom to bottom, peaking at +/- 30 deg. Two
stacked protons then give four saucers, and the south saucer of the top one meets the north saucer of the bottom one. The space inside is
thin, the meeting zone is denser, so a neutron moving outward would run into extra collisions and be held in.

**Checked against existing runs** (scripts reference/tc80/saucer_map.py, radial_from_motion.py):

- **Thin inside: yes.** Photon density at the mid plane (map q76_f, 1 = free field): 0.20 at r < 0.5, 0.26 at 0.5-1, 0.43 at 1-1.5, 0.70 at 1.5-2,
  0.94 at 2-2.5. This includes the space the neutrons themselves take up.
- **That is what holds them.** By source (q80_3), inward on neutron 1: field photons **+1063**, its own +125, the other neutron -243, the protons'
  own output **-381**; total +564. The protons' output pushes out; the thicker field outside pushes in harder.
- **No dense wall where the discs meet.** Density 0.94-0.98 at r 2-3.5.
- **The push falls with distance** in the free runs, from the motion itself (seeds 49344 and 1): about 360-420 at r 1.14-1.24,
  260-345 at 1.5-1.7, 180-290 at 2.0-2.5, 50-110 at 3-3.8. Always inward, no rise. The protons were opening at the same time (p-p 4.3 -> 6.5), so
  this is not a clean test of the idea.
- **The saucers are missing from the model.** Release latitude of proton 0 (new output line): a single hump, highest at the equator, nothing beyond
  20 deg; the field near each proton peaks at the equator too.

**Mathis has the angle.** geomag.pdf: the heaviest photon charge is emitted at 30 N, "Not at the equator", the heaviest anticharge at 30 S.
Also magmom.pdf (+30 / -30, averaging at the equator).

**Knob (off by default):** `CFM_D_SAUCER = 30 | 15 | 0`: an escaped photon keeps its azimuth and hemisphere, its latitude is squeezed to a narrow
band about that angle, and its spin turns with it. 0 is a flat-disc control. Measured release: 30 -> 25 to ~32 deg on both sides, 0 -> within 5 deg.
It is **imposed**: PHYSICS_REFERENCE wants the 30 deg to come out of the spin geometry, so if it helps, the maze exit is what needs fixing.
Knob off gives the same log as cfm79.

**Queued 2026-12-26** (cfm81.exe): gates; frozen sandwich with 30 deg at neutron r 1 (map), 1.5, 2, 3 and flat at r 1 (map) on ISABELLE; the same
distances with the output as it is now on ESTELLE (tc81/q81f.sh). A wall shows as a push that rises with distance. Then a long self-force
calibration at 30 deg, needed before any free run with it.

### 15.82 BUG: the photon field lined its own spins and travel up (2026-12-26)

**How it showed.** The queue81 answers did not fit §15.79-80. Turning torque on the neutron pair about z, per 50 tu:

| run | start | end |
|---|---|---|
| seed 2, 1200 tu | +238 | about -260 (crosses zero near 550 tu) |
| protons turned over, seed 1, 600 tu | -230 | **-309, never reverses** |
| protons turned over, seed 2, 600 tu | +300 | +340 |
| protons turned over, seed 3, 600 tu | -116 | +197 (crosses zero near 200 tu) |
| field half and half, seeds 1 and 3 | about 0 | about 0 |
| field 1/3, seed 1 | -405 | -321 |

A torque made by the protons had to reverse in all three turned-over runs. The free run held for 900 tu first (seed 1) came apart as
before (n-n 2.2 at 461 tu, turning 48 deg per 100 tu at the end of the hold). So something in the field held a direction for hundreds of tu.

**What it is.** New readout `field_order` (net flow, spin and swirl of the photons by radius; CFM_D_ORDER=N in report_deuteron, always in
report_photon_mix_profile). In a sealed periodic box (half size 1.5) with **no bodies at all**, the net spin (1 = all aligned at edge c) went

| field | old rule | new rule |
|---|---|---|
| size mix 1,1,1,1, phi 2/3, seed 1 | 0.10 at 9 tu, 0.38 at 12, **0.59 from 18 on, for good** | under 0.003 for 150 tu (seeds 1 and 2) |
| size mix, phi 1/2 | the same, 0.59, another direction | not run |
| plain level-0 field | 0.19 at 30 tu, **0.33 from 60 on**, spins along one line 100% | under 0.002 for 120 tu |

Sampling error 0.0017. In the open ball (R_D 6, prefilled) the inner 1.5 went 0.004 -> 0.014 -> 0.038 in the first 6 tu. The direction is
picked by chance.

**Cause.** The twist grip evens out the two photons' spins about the contact line and so loses spin energy. PinnedC (§13.5) gave that energy back by
scaling BOTH spins by one factor. That also scales the spin they share, so it makes angular momentum from nothing: averaging plus
pumping is a recipe for alignment. §13.2 asks for angular momentum to be conserved, and the contact itself does conserve it; only the energy
return broke it. RS1 checked energy and |v| for PinnedC, not spin angular momentum, so no gate saw it.

**Fix, first part (default on).** The energy goes back into the pair's relative spin only; the shared spin stays as the contact left it
(`rough_sphere::pin_pair_keep_spin`, same in dsmc_collide.wgsl, `RoughParams::pin_keep_spin`). `CFM_P_PINSPIN=scale` brings the old rule back.
New test `pin_keeps_spin_angular_momentum` (exact to 1e-9, and the old rule must fail it); GPU matches CPU; 25/25 dsmc gates pass.

**What this touches.** The old rule has been in every PinnedC run since 2026-09-29. How far each one was affected depends on the time it
ran and on how fast photons leave its ball, so nothing is thrown out unseen, but these need repeating before they are used: the pair-turning torque and the
seesaw (§15.78-80), all free lifetimes, the self-forces (+82, +13), and the lone proton's sideways push of random direction (§15.63), which is
just what a randomly aligned field would give. The claims "the drive is from the protons" and "all seeds settle near -320" (§15.79-80) are **withdrawn**.

**Second part: travel lined up too, and brought the spins back.** With only the spin fix the open ball (R_D 6, no bodies) looked clean to about 80 tu
(seeds 1 and 2) and then went bad: at seed 1 the inner net spin was 0.007 at 100 tu, 0.027 at 150, 0.11 at 210-230, and from 170 tu the travel directions
gathered along one line (line order 0.23 at 210 tu; 0 = even, 1 = one line). In the sealed box the same happened from about 105 tu. Cause: PinnedC put each
photon back to its own speed without keeping the pair's momentum (§13.5 accepted a 0.9% drift).

**Fix (default on, `RoughParams::pin_keep_momentum`, `rough_sphere::pin_velocities`).** With both speeds and the total momentum fixed, two photons have one
freedom left: a turn about their total momentum. The contact mechanics pick that turn, so speed c, energy and momentum are all exact. RS1 box,
PinnedC: momentum drift 4e-9 (was 5e-3; the old way is now the control that must fail). GPU matches CPU to 5e-6; 25/25 dsmc gates. `CFM_P_PINMOM=off` = the
old way.

Half-scale copy of the open ball (reference/tc82/half.sh: R_D 3, lambda 0.15, 1/8 of the photons; its times doubled here), inner net spin and travel line order:

| rule | spin | line order | to |
|---|---|---|---|
| spin fix only | up to 0.084 | up to 0.088 | 300 tu |
| spin + momentum fix | 0.005 at most (error 0.0013), comes back | noise (0.001-0.004) | 300 tu |
| both, lambda 0.9 | 0.004 at most (error 0.0014) | noise | 500 tu |

A bias in the stacking axis was suspected for the slow spin growth; the momentum fix alone removed the growth, so the stacking rule is unchanged
(`CFM_P_STACKSENSE=random` is there as a test knob, not used).

**The mean free path has to be reset.** In an even field nearly every photon climbs to the top level (98% at the centre; about 40% in the aligned field), which is the
biggest target, so CFM_C_LAMBDA=0.3 really gave a path of **0.065** between hits: below the cell (0.25) and about one step (0.06), so not resolved.
In the aligned field it was 0.16. Nominal **0.9 gives 0.31**, the value meant all along. Steady path by nominal lambda: 0.3 -> 0.065, 0.9 -> 0.31, 1.2 -> 0.47, 1.5 -> 0.65.

**The empty ball is not quite even.** Photons enter with the birth mix and grow on the way, so ones going in are smaller targets than ones coming back
out, and density builds up inside: centre 1.27 at lambda 0.3, 1.14 at 0.9, 1.09 at 1.2 (1 = outside). It is steady and has no direction, but it slopes down
outward, which pushes bodies off the centre outward a little. Feeding the ball with an already aged mix would remove it. Not done; the size of the push is not measured.

New standard setup: lambda 0.9, at least 200 tu to settle (300 used).

The rest of queue81 (saucers, distances), q81e/q81f and queue82 after its first run used unrepaired rules and were stopped; to be redone.

Queued (cfm86.exe, scripts/isabelle/queue83 and reference/tc83/q83e.sh): frozen sandwich, protons as before and turned over, seeds 1, 2, 3, 200 tu; long self-forces.

### 15.83 The He4 sandwich on the repaired field (2026-12-26)

Setup as §15.79 (pnnp, neutron opening 0.5, frozen) with cfm86, lambda 0.9, 300 tu to settle, 200 tu measured. Raw forces (the fixed self-force
taken out again); +/- is the standard error over 50 tu blocks or seeds.

| run | torque on the neutron pair | each neutron, inward | each proton, outward |
|---|---|---|---|
| seeds 1, 2, 3 | +23, +17, +34 (mean **+25 +/- 5**) | 578-601 | 69, 72, 69 |
| protons turned over, seeds 1, 2, 3 | -12, -3, -12 (mean **-9 +/- 3**) | 568-585 | 67, 70, 70 |

- **The spin-up was the bug.** The torque was about -320 and followed the start; now it is +25, the seeds agree, and it changes sign with the protons.
  With I = 1.4e7 it turns the pair by about 5 deg per 100 tu after 500 tu, far below the 49-54 the inward push can hold. The size after turning over is not
  the same (25 against 9), so a small part may not come from the protons.
- **The neutrons are still held**, 570-600 inward each.
- **The old neutron self-force (+82) looks like an artefact:** along their own axes the neutrons feel -7..+10, the protons 0..+10. A long lone run is queued (q83_5_self).
- **The protons are pushed out, about 70 each.** By source (q83_1, body 0 / q83_e1, body 3): the field, shaded by the rest, **+142 / +137** inward; the two
  neutrons' output **-190 / -203**; the other proton -22 / -23; own output coming back -6 / -8; recoil +16 / +18. **Corrected by §15.84:** about 45 of the 70 is the
  density slope of the empty ball, which hides inside the field's share.

Queued: free runs, seeds 1, 2, 3, self-forces 0, 1000 tu; saucer output 30 deg against flat (§15.81); neutron openings 0.40 and 0.45, to see how the push on the protons
goes with the neutrons' strength (at 0.5 a neutron now takes in 0.40 of a proton's photons; 0.37 in the old field; Mathis, deut.pdf, about 0.34).

### 15.84 Free sandwiches on the repaired field, and the slope of the empty ball (2026-12-26)

Fresh feed, lambda 0.9 (cfm86) unless stated.

**Free runs, opening 0.5, seeds 1 and 3 (q83_g1, g3).** No spin-up: the neutron pair turned 1-3 deg in 450 tu and stayed at 2.00-2.03 apart (it used to
part at about 460-520 tu). It fails another way: the protons drift off along the axis, p-p 4.0 -> 4.25 (150 tu) -> 4.8 (250) -> 5.9-6.0 (351) -> 7.6-7.7
(451), the same in both seeds, pushed outward harder the further they are.

**Self-forces are zero (q83_5_self, 500 tu, at the centre).** Neutron +5 along its axis, proton +5 (blocks -4..+13). The +82 and +13 were the field bug.

**The empty ball pushes.** The same lone bodies 2 radii off the centre along z (q83_g2): proton **+50 outward** (blocks 39, 54, 56), neutron 38 inward. That
is the density slope of §15.82 (14% denser at the centre). It is about 45 of the 70 that push each proton out.

**Neutron strength (frozen, seed 1, one run each).** Intake = neutron captures / proton captures.

| opening | intake | proton, outward | less the slope (45) | each neutron, inward |
|---|---|---|---|---|
| 0.50 | 0.40 | +69 | about +25 | 590 |
| 0.45 | 0.32 | +21 | about -25 | 552 |
| 0.40 | 0.25 | -22 | about -65 | 523 |

Mathis's figure (deut.pdf) is about 0.34. The subtraction assumes the pushes add; the flat-field runs below replace it.

**Saucer output (frozen, seed 1, neutrons at r 1).** 30 deg: neutrons 466 inward (589 without), protons +40 out (69 without). Flat: 589 and +78. At contact
the 30 deg saucers hit the neutrons more (-128 against -65 per proton on the near side), so they are held less, not more. The idea itself is about
the push further out, which is queued.

**Fix for the slope: `CFM_P_FEED=aged`** (off by default; a number = outer edge speed). Field photons keep their birth level, so their mass, but come in fully
stacked, with a random outer axis and an outer edge of 0.6. They then have nothing left to grow into on the way to the centre. Half-scale empty ball (cfm88):

| feed | lambda (full scale) | centre density / outside | collisions per tu | rms edge |
|---|---|---|---|---|
| fresh | 0.9 | 1.14 | 3.09 M | 0.88 |
| aged, edge 1 | 1.5 | 1.01 | 2.90 M | 1.45 |
| aged, edge 0.6 | 1.5 | 1.01 | 2.88 M | 0.86 |

So aged at lambda 1.5 has about the old free path (0.31) and the old spin. Net spin and line order stay within error (150 tu at edge 1, 50 at 0.6). With the feed off the run
is digit for digit the same as before; 46 dsmc and 14 rough gates pass (cfm87; cfm88 differs only in the aged branch). It stands for a field that
has been meeting itself for a long time before it reaches us. An assumption: every field photon is then at level 3.

Queued on the flat field: lone bodies at z 2 (should now be about 0); frozen 0.45 and 0.40; neutrons at r 1, 2, 3 with and without saucers (ISABELLE,
queue84); free runs at 0.45, 0.40, 0.5 (ESTELLE, tc84/q84h.sh).

### 15.85 The sandwich on the flat field: weaker neutrons hold it twice as long (2026-12-26)

Aged feed, lambda 1.5, self-forces 0, seed 1, one run each (queue84, tc84/q84h.sh, cfm88).

**Free runs**, distance between the protons (4.00 at the start; neutrons 2.00 apart):

| time | 0.50 (old field, q83_g1) | 0.45 | 0.40 |
|---|---|---|---|
| 150 | 4.25 | 4.06 | 4.02 |
| 351 | 5.91 | 4.47 | 4.05 |
| 451 | 7.62 | 5.01 | 4.07 |
| 651 | - | 7.22 | 4.14 |
| 852 | - | - | 4.46 |
| 952 | - | - | 4.98 |

At 0.40 it keeps its shape for about 750 tu, the longest a free sandwich has held, then opens the same way: slowly at first, then faster and faster. Neither spins
up (13-18 deg at 0.45, 3 deg at 0.40). While opening, the neutron pair tips (dip 17-32 deg). Seed 2 at 0.5 on the old field (q83_6) also kept its neutrons together.
The 0.45 and 0.5 columns differ in the field as well as in the opening.

**Frozen**, mean of four 50 tu blocks: protons +15 outward each at 0.45, -27 (inward) at 0.40; neutrons 463 and 473 inward; intake 0.32 and 0.25.

**The empty-field push is only halved, not gone.** Lone bodies at z 2 (q84_1): proton +27 outward (34, 21, 25), neutron 23 inward (33, 22, 15); +50 and 38 on the old field.
The density is flat now, so something else pushes. Suspect: the edge of the ball. A body's own output is scattered back to it from the field around it; on the
side nearer the edge (4 away, against 8) more of it escapes. Test running on ESTELLE: the same bodies in a ball of radius 8 with the same number of photons
(n_a 3400, tc84/q84l.sh). If that is the cause, the opening at late times is partly the edge as well, since the push grows as a proton nears it.

### 15.86 The leftover push is mostly the edge of the ball (2026-12-26)

Lone bodies at z 2 in a ball of radius 8 with n_a 3400 (q84_l1, 300 tu in three blocks). Forces scale with n_a, so they are multiplied by 8000/3400 to compare:

| ball | proton, outward | neutron, outward |
|---|---|---|
| radius 6, fresh feed | +50 | -38 |
| radius 6, aged feed | +27 (34, 21, 25) | -23 (-33, -22, -15) |
| radius 8, aged feed | **+13** (24, -1, 16) | **+6** (10, -8, 18) |
| at the centre, radius 6, fresh | +5 | +5 |

The radius 8 values are within their error (about +/- 7) of the centre values. The neutron's push has gone and the proton's has at least halved; a few units on the proton
can't be ruled out. A body whose own output escapes more easily on one side is pushed that way. In a radius 6 ball this grows as the protons part, so the late, speeding-up
part of the openings in §15.84-85 is not to be trusted.

**New runs: radius 8, n_a 3400 (same cost), aged feed, lambda 1.5.** Free runs need mass, inertia and spin x 0.425 (2.975e6, 1.19e6, 3.719e5) to move the same per tu.
Running on ESTELLE (tc84/q84m.sh): free at 0.45, 0.40, 0.5. ISABELLE stays at radius 6.

### 15.87 Saucer distance test: 30 degree saucers loosen the hold (2026-12-26)

The user's idea (§15.81): a neutron moving outward meets the two saucers and is pushed back. Frozen sandwich, flat field, radius 6, opening 0.5, seed 1, protons at
z +/- 2, neutrons at r. Push on each neutron, + = inward (error over four 50 tu blocks):

| neutrons at r | output as it is now | saucers at 30 deg |
|---|---|---|
| 1 | 463 +/- 3 (opening 0.45) | 410 +/- 8 |
| 2 | 451 +/- 5 | 114 +/- 7 |
| 3 | 119 +/- 4 | **-63 +/- 6 (outward)** |

A wall would show as a push that rises with distance. With the saucers it falls faster and has turned outward by r 3. Why: the saucers run through the place the neutrons move into,
and hit them from the inside. The part of the idea that holds is the thin space between the protons: with the present, flatter output the push stays level
from r 1 to 2, a good strong hold. The knob stays off. Not settled: Mathis does give 30 deg (geomag.pdf), and here the angle is imposed in a narrow band.

With the present output and the neutrons at r 2, the protons are pushed **inward** by 89 each (79 at r 3); at r 1 it was +15 to -26.

Queued on ISABELLE (queue85, radius 6, frozen): protons at z 2.5 for openings 0.40, 0.45 and 0.465, with lone bodies at z 2.5 to subtract the ball edge; opening 0.465
(intake about 0.34) at z 2; second seeds of 0.45 and 0.40. This shows whether the push on the protons turns inward or outward as they part.

### 15.88 The sandwich opens in the bigger ball too: the protons sit on an unstable balance (2026-12-26)

**Free, radius 8 ball** (tc84/q84m.sh, seed 1, one run each), distance between the protons:

| time | 0.45, radius 6 | 0.45, radius 8 | 0.40, radius 6 | 0.40, radius 8 |
|---|---|---|---|---|
| 351 | 4.47 | 4.30 | 4.05 | 4.07 |
| 451 | 5.01 | 4.59 | 4.07 | 4.16 |
| 651 | 7.22 | 5.93 | 4.14 | 4.62 |
| 952 | - | 10.42 | 4.98 | 7.31 |

So the opening is real, not made by the edge of the ball. At 0.45 it is slower in the bigger ball; at 0.40 it starts sooner (one seed each, so the order of those two is not settled). "0.40 holds for
750 tu" (§15.85) becomes about 500. The neutron pair tips while the protons leave (dip 40-52 deg at the end). At 0.5 (q84_m3) it opens fastest: 4.19 at 150, 5.38 at 351, 6.65 at 451, 10.50 at 651, with the neutrons still together (2.04) and little turning.

**Frozen, radius 6** (queue85; averages by tc85/push.py). Push on each proton, + = outward, over four 50 tu blocks:

| opening (neutron intake) | protons at z 2, seed 1 | seed 2 | at z 2.5, seed 1 | at z 2.5 less a lone proton's push (+32) |
|---|---|---|---|---|
| 0.40 (0.25) | -26 | -19 | +88 | +56 |
| 0.45 (0.32) | +14 | +9 | +130 | +98 |
| 0.465 (0.34, Mathis deut.pdf) | +24 | - | +142 | +110 |

The z 2 columns are raw (a lone proton at z 2 gets +27 in this ball). At every strength the push turns more outward as the protons part. Near z 2 it is close to zero, so the
protons sit at a balance point that is unstable: any slip outward grows. Weaker neutrons only move the balance point a little; they can't make it a hold.
The neutrons are pushed inward by 374-411 at z 2.5.

**What does push the protons inward:** neutrons further out. At r 2 it was -89, at r 3 -79 (§15.87, opening 0.5). But a pair at rest is pressed together to r 1, where the
protons are loose. A pair that circles the axis stays out by itself: the inward push is about level from r 1 to 2 (463, 451), so a circular path there should be steady
(it is as long as the push falls more slowly than 1/r^3). Mathis has the alpha spinning as a whole (oxygen.pdf: "once we start spinning the alpha"). He gives no
rate that I found; the rate here follows from the measured push, about 38 deg per 100 tu at r 1.5 and 33 at r 2.

**New knob `CFM_D_VEL`** ("x,y,z;...", in c, one per body): starting velocities, free motion after that. Off by default (cfm89 without it prints the same as cfm88 over 60 steps).

Running: free, radius 8, opening 0.45, neutrons started on a circular path at r 1.5 (seeds 1, 2) and r 2 (tc88/q88n.sh, ESTELLE; compare q84_m1). ISABELLE (queue88): frozen push
map at 0.45 with neutrons at r 1.5 and 2, protons at z 1.5 to 3. What would count as success: the push on the protons is inward beyond some distance and outward closer in.

### 15.89 With the neutrons further out the protons are pushed back in; the circling dies by drag (2026-12-26)

> The free runs here used a faulty turning rule (§15.90); the frozen push map stands.

**Push map** (queue88, frozen, opening 0.45, seed 1, radius 6). Push on each proton, + = outward, over four 50 tu blocks (error 1-5). Raw: a lone proton gets +27 at z 2 and +32 at
z 2.5 from the ball edge, so the real push is more inward than shown. Neutrons pushed inward by 286-753.

| protons at z | neutrons at r 1 | r 1.5 | r 2 |
|---|---|---|---|
| 1.5 | (bodies overlap) | -177 | -137 |
| 2 | +14, +9 | **-92** | **-84** |
| 2.5 | +130 | -9 | -34 |
| 3 | - | - | +7 |

With the neutrons at r 1.5 or 2 the protons are pushed back in out to about z 2.5-3 (further, after subtracting the edge), and harder the closer they are; so there is no balance point near z 2 to
fall off, and what stops them is contact with the neutrons. With the neutrons touching (r 1) the protons are loose. The hold depends on keeping the neutrons apart.

**Free, neutrons started on a circle at r 1.5** (q88_n1, radius 8, opening 0.45, seed 1; compare q84_m1, same but at rest):

| time | proton distance, circling | at rest |
|---|---|---|
| 351 | 4.02 | 4.30 |
| 451 | 4.06 | 4.59 |
| 551 | 4.07 | 5.10 |
| 651 | 4.26 | 5.93 |
| 952 | 5.39 | 10.42 |

It holds for about 550 tu, against 250 at rest (distance above 4.1 from 581, against 220). But the circle shrinks: by t 260 the neutrons are back at r 1.07. The measured inward push at r 1.5 is 580, not
the 460 the speed was set for, and the circling loses angular momentum steadily, 13.8 to 5.5 (e-3) over 800 tu: exponential, time constant about 865 tu (tc88/orbit.py). The opening
starts once they have settled at r 1.

**Do the protons drive the circling?** Hardly: the mean torque per neutron about the axis is +9 to +20 with neutrons at r 1-2 and protons at z 2 (errors 3-12, six runs, all positive). Keeping up the circle
against the drag needs about m r v / 865 = 135. A tenth of it.

**The drag is set by the body mass, and 7e6 has no source** (a choice for short runs; no derivation in this document). Drag time goes as m; circling period as sqrt(m); so heavier
bodies turn more times before slowing, and need less drive (the torque needed goes as 1/sqrt(m); equal to the measured drive near m x 100). Mathis: the proton recycles 19 times its own mass per second (fine3.pdf, xpart.pdf), so its
recycling drag time would be about 1/19 s. The same measure here (mass / captured mass per time, about 2500 for a neutron) gives 2800 tu, 3.8e-19 s with r 40.9 fm and c.
So light bodies exaggerate the drag by a very large factor, for this and for every earlier free run.

Running: bodies 16 x heavier (motion 4 x slower, drag time 16 x longer), 6000 tu = 1500 tu of the light runs. ISABELLE (queue89, radius 6): circling r 1.5 seeds 1 and 2, and the same
at rest. ESTELLE (tc88/q88p.sh, radius 8, after q88n): r 2 and r 1.5. If the hold is real, circling should keep the protons near and the one at rest should open.

### 15.90 BUG: the turning rule made wobble out of nothing; free runs with body spin need repeating (2026-12-26)

**How it showed.** The first run with 16 x heavier bodies and circling neutrons (q89_1, radius 6) sat still to about 1400 tu, then opened (p-p 4.12 at 2016, 5.0 at 3024) while the field pushed both
protons inward all the time (20-97). Momentum bookkeeping (tc88/kicks.py: parting speed against the measured push / mass): field total -373, everything else +480 (1e-5 c). The rest
could only come through the contacts.

**Test without the field** (`contact_shape::tests::report_circling_contact_toy`: the harness's contact and turning rules, constant pushes). The contacts conserve energy
(made energy 0.00), but the tumble energy of the bodies grew with no contact and no torque: 38 -> 8164 -> 2.0e6 in 960 tu steps.

**Cause.** The axis was stepped forward about w_perp and L was held fixed. Such a step moves the axis along the tangent of its circle round L, so the circle gets bigger each time: by
1 + (L_s dt / I)^2 / 2 per step, a time constant of 2 I^2 / (L_s^2 dt) = **341 tu** for the wobble (171 for its energy) at L_s / I 0.3125, dt 0.06. All the He4 and chain runs used that ratio, also with
scaled masses. The bodies then rattle on each other and the contacts turn tumble into parting speed. The field's drag hides part of it for light bodies, not for heavy ones.

**Fix** (`rust/src/gyro.rs`, default): the axis moves on its exact circle round L, at |L| / I. Tests: a free wobble keeps its size over 1200 tu to 0.1%; the old rule grows as the formula says; a steady torque makes the
axis circle at torque / spin. `CFM_D_TURN=old` repeats old runs. In the field-free test the total energy now holds over 6000 tu, and with small uneven starts (1e-5 to 1e-4 c) the
circling sandwich stays together; with 3e-4 it opened, but there the constant pushes have no sideways hold.

**What it touches.** Every free run with INERTIA and LSPIN since 2026-10-01 (commit 7f48679), and the free lone proton of §15.62. Frozen runs (forces, torques, push maps) are not affected. In
particular:
- How long free sandwiches and chains last (§15.72-89) is not to be trusted until repeated. The exponential tilt growth of the free n-p-n (§15.73, 120-160 tu) had a part from this.
- The at-rest opening at 0.45 (q84_m1) was mostly the field's push by the same bookkeeping (field +1410, other +71), so its direction stands; the timing may change.
- The gain from circling (§15.89) and the heavy run need repeating.

**Contacts stay fully bouncy.** hof.pdf: with charge included "all collisions should be elastic". New knob `CFM_D_BOUNCE` (1 = as before) for tests only.

**Also from the light circling runs (old rule):** seed 2 at r 1.5 (q88_n3) went like seed 1 (p-p 4.12 at 551, 4.89 at 952). Started at r 2 (q88_n2) the neutrons are clear of the proton faces: the
protons fell in between them (p-p 2.4-2.5 from 351) and the neutrons moved off (r 3.7 at 952). In the good arrangement the protons rest on the neutrons' flat ends at p-p 4.0, held on by the push; that
needs the neutrons inside r 2. (In the frozen map of §15.89 the row z 1.5 with neutrons at r 1.5 overlaps in this contact shape.)

Running with the fix (cfm90): ESTELLE tc90/q90r.sh (radius 8): at rest 0.45 seeds 1 and 2, at rest 0.40, circling r 1.5, circling 16 x heavier. ISABELLE queue90 (radius 6, 16 x heavier): circling seeds 1
and 2, at rest.

### 15.91 With the turning fixed, circling neutrons hold the free sandwich together for as long as they circle (2026-12-26)

Repeats of §15.89 with the exact turning rule (cfm90), opening 0.45 unless stated, trace contacts, no imposed rule on the neutrons except the starting speed.

| run | ball | body mass | neutrons start | p-p passes 4.1 at | p-p at the end |
|---|---|---|---|---|---|
| q90_r1 seed 1 | 8 | 1 x | at rest, r 1 | 281 | 9.0 at 952 |
| q90_r4 seed 2 | 8 | 1 x | at rest, r 1 | 240 | 11.6 at 952 |
| q90_r3 seed 1, opening 0.40 | 8 | 1 x | at rest, r 1 | 381 | 6.1 at 952 |
| q90_r2 seed 1 | 8 | 1 x | circling, r 1.5 | **832** | 4.25 at 952 |
| q90_2 seed 1 | 6 | 16 x | at rest, r 1 | 792 | 8.6 at 2952 |
| q90_1 seed 1 | 6 | 16 x | circling, r 1.5 | **never in 6000** | 4.01 |
| q90_3 seed 2 | 6 | 16 x | circling, r 1.5 | **never in 6000** | 4.01 |
| q90_r5 seed 1 | 8 | 16 x | circling, r 1.5 | **never in 6000** | 4.04 |

(Time runs 4 x slower for the 16 x heavier bodies: 6000 tu there = 1500 of the light runs, against 200 for the at-rest one to open. The neutrons made about 1.8 turns.)

- **This is the first free He4 sandwich to stay together for a whole long run.** Both ball sizes agree. Body axes stay within 1 deg, protons within 0.14 of the axis, neutrons level with the middle (z 0.01).
- **Why, by the bookkeeping** (kicks.py). At rest, 16 x: speed of parting +503, field +501, everything else +1 (1e-5 c): the field alone opens it, as the push map said. Circling: field -818 (radius 6) and -863
  (radius 8), cancelled by the contacts: the protons are pressed on the neutrons all the time. The light 0.40 run got +50 to +250 of its parting speed from contacts, the rest from the field.
- The heavy at-rest run also shows the fix works: the unexplained part was +480 in the circling run with the old rule (§15.90).

**The circling still dies.** It loses angular momentum with a time constant of 14900 and 13400 (radius 6, two seeds) and 13600 tu (radius 8), against 970 for the light bodies: 14-15 x, so the drag time goes with the mass as expected (tc91/decay.py).
The loss is 26-28 (radius 6 units) per neutron. The radius breathes between 1.5 and 1.1 and drifts in. The light run opened when r^2 x rate had fallen to about 7e-3, which is 1.75e-3 at 16 x; from 2.83e-3 at 5664
that comes at about **12500 tu**: a prediction to test.

**Do the protons drive it?** The at-rest runs do start turning, always the same way as the protons (+21, +17, +23, +3 deg), which fits a drive of about 10 per neutron, as measured frozen (+9 to +20). Against a loss of 26 that is not enough
at 16 x. The drag torque goes as the circling speed, so as 1/sqrt(mass): drive and drag would balance near 200 x the light mass (1.4e9). Above that the circling would keep itself going, or even widen. The
real recycling drag is far weaker still (§15.89). This is an estimate from two rough numbers, not a result.

**Limits.** The circling was put in by hand at the start; nothing here shows how it begins. Two seeds in the radius 6 ball, one in the radius 8 ball. Starts were symmetric. The body mass has no source.

**Running.** ISABELLE queue91: circling the opposite way (if the protons drive, it must fade faster), long frozen averages of the drive torque at r 1.2, 1.5, 1.8 (seed 2), and the 16 x run to 15000 tu for the
prediction. ESTELLE tc91/q91e.sh, 16 x, 3000 tu each: one proton 0.3 off the axis, one proton tilted 10 deg, and the opening nearest Mathis's 0.34 (deflect0.465).

**First follow-ups (2026-12-27).**
- *One proton started 0.3 off the axis* (q91_e1, radius 8, 16 x): still closed at 3000 tu, p-p 4.00; the protons end 0.03 and 0.15 off, axes within 1 deg. An uneven start is pulled in, not blown up.
- *Circling against the proton spin* (q91_1, radius 6, 16 x) holds just as well (p-p 4.02 at 2880) and fades at the same rate. Mean torque per neutron over t 100-2900 (tc91/drive.py): -26.2 and -31.9 with the spin
  (seeds 1, 2), +27.1 against it. A drive of +11 should give about -16 and +38 around the same drag. Half the sum is -1 +/- 2: **while circling, no drive by the protons is seen.** The estimate above of a
  balance near 200 x the light mass is withdrawn.
- *Held still*, neutrons at r 1.5 on the x axis, seed 2, 1200 tu: +11.4 +/- 3.3 (seed 1: +13 +/- 7). So the torque is there when held on the grid axis and not over a circle. Suspect: it depends on the direction from the
  grid. Test running: the same frozen setup turned 45 and 22.5 deg (q91_4b-d).
- Next on ESTELLE: 64 x heavier, circling (tc91/q91f.sh).

**One proton started tilted 10 deg** (q91_e2, radius 8, 16 x, 3000 tu): still closed, p-p 4.13 at the end (4.11-4.19 since t 600), still pressed in from both sides. The axis did not move:
10 deg tilted the whole time, pointing the same way (an "11 to 8 deg" in the first summary was rounding of the logged 2-decimal axis; late.py now uses the sideways part). Nor could it: the torques of about 10 on
a spin of 5.95e6 turn it by 0.3 deg in 3000 tu. So the run shows that the alpha stays closed with a proton held tilted by its own spin, and says nothing about whether the field rights a tilt. The "axes within 1 deg"
of the other heavy runs is the same stiffness, not a restoring force.

**Does the direction from the grid matter to the held-still torque?** Per neutron, opening 0.45, 1200 tu each, protons at z 2:

| neutrons at | seed | torque |
|---|---|---|
| r 1.2, 0 deg | 2 | +4.3 +/- 2.9 |
| r 1.5, 0 deg | 2 | +11.4 +/- 3.3 |
| r 1.8, 0 deg | 2 | +15.0 +/- 4.0 |
| r 1.5, 22.5 deg | 2 | +10.4 +/- 3.5 |
| r 1.5, 45 deg | 2 | +2.1 +/- 3.7 |
| r 1.5, 45 deg | 1 | +4.7 +/- 4.0 |

Lower at 45 deg, but only by 2 errors: a hint, not a finding. All six are positive, average at r 1.5 about +9 +/- 2 over directions, still against -1 +/- 2 (plus seed scatter, about 3) from the circling runs. Open.
Hidden losses are ruled out: free runs now print the field torque summed step by step, and the torque the motion shows; for the pair they add up the same, so the contacts take nothing (cfm91, output only; the
rest of a short run prints identically to cfm90). Running: circling against the spin seeds 2 and 3, with it seed 3 (ISABELLE queue92).

**Opening nearest Mathis's 0.34** (q91_e3, deflect0.465, radius 8, 16 x, circling, 3000 tu): closed throughout, p-p 4.00 at the end, protons pressed in by 38-47 as at 0.45, and the circling fades about as fast
(-11.3 +/- 0.5 against -13.1 +/- 0.7 per neutron, one seed each). So the hold does not need the opening tuned away from his number (deut.pdf).

**The long run opened, at about 8200 tu; the 12500 predicted above was wrong** (q91_5, radius 6, 16 x, opening 0.45, seed 1, 15000 tu asked). p-p first above 4.05 at 6984, last below 4.05 at 7920, above 4.1 from
8184, 5.0 at 9864, 9.4 at 11500. No body tilted; the protons stayed within 0.1 of the axis until it opened. Why the prediction missed: the pair loses a steady amount (loss about 25 per neutron throughout), not a steady
fraction, and it opens at r x v = 2.4e-3, not at the 1.75e-3 scaled from the light run.

**What does the holding: the neutrons' distance from the axis** (tc91/pushr.py, all rows of this run with p-p below 4.05; push on each proton, + = inward; the errors ignore that rows follow each other):

| neutrons at r | push in | r x v, 1e-3 |
|---|---|---|
| 1.45-1.50 | +89 +/- 1 | 4.0 |
| 1.35-1.40 | +88 +/- 1 | 3.7 |
| 1.25-1.30 | +79 +/- 2 | 3.3 |
| 1.15-1.20 | +62 +/- 3 | 2.8 |
| 1.10-1.15 | +43 +/- 4 | 2.8 |
| 1.05-1.10 | +12 +/- 6 | 2.7 |
| 1.00-1.05 | -25 +/- 10 | 2.5 |

The push turns outward near r 1.05, just outside touching (r 1). It agrees with the frozen map (§15.89, where + is outward: -92 at r 1.5, +9 to +14 at r 1). So the chain is: drag slows the circling, the neutrons sink towards the axis,
the inward push on the protons goes to nothing, the sandwich opens. Anything that keeps the neutrons beyond about r 1.1 should keep it closed; circling is the only thing found that does.

**So this He4 is long-lived, not stable.** It stayed closed for about 8000 tu on a start given by hand and has nothing that renews the circling. How long it lasts goes with the body mass, which has no source here.
Running: 64 x (tc91/q91f.sh), and starts at r 1.15 with r x v 2.1e-3 and 2.9e-3 to test the threshold directly (tc91/q91g.sh: the first should open, the second hold for its 1500 tu).

**64 x heavier, circling** (q91_f1, radius 8, opening 0.45, seed 1, 6000 tu): closed throughout, p-p 4.00, no tilt, protons within 0.08 of the axis, pushed in by 40-45 all run (radius 8 units); neutrons between r 1.38 and 1.52.
The circling's decay time is about 54500 tu against 13600 at 16 x in the same ball: 4.0 x for 4 x the mass, so 970, 13600, 54500 for 1, 16, 64 x. Loss per neutron -9.5 +/- 1.6 (first half) and -7.5 +/- 1.5 (second), so the
circling does not keep itself going at this mass either. Limits: one seed; no at-rest run at 64 x to compare with; in 6000 tu the neutrons made just under one turn (motion is 2 x slower than at 16 x), so this is a shorter test
than the 16 x runs, not a longer one.

**The threshold tested directly** (tc91/q91g.sh, radius 8, 16 x, opening 0.465, seed 1, 1500 tu, neutrons started at r 1.15; the outcomes were written down before the runs):

| started with r x v | neutrons at r | outcome |
|---|---|---|
| 2.1e-3 | sank to 1.03 by t 400 | **opened**: p-p above 4.05 from 552, 4.1 from 648, 4.5 at 1464 |
| 2.9e-3 | 1.10-1.18 | **closed throughout**, p-p 4.00, r x v 2.69e-3 left at the end |

As predicted from the long run. In the first one the push on the protons averaged about zero once the neutrons were near r 1.05, so it parts slowly. One seed each.

**The protons do not drive the circling: three seeds each way** (queue91, queue92; radius 6, 16 x, opening 0.45, mean loss per neutron t 100-2900):

| seed | with the protons' spin | against it |
|---|---|---|
| 1 | 26.2 | 27.1 |
| 2 | 31.9 | 29.0 |
| 3 | 28.4 | 29.3 |
| mean | 28.8 | 28.5 |

A drive would show as half the difference: -0.2 +/- 0.9. All six stayed closed to 3000 tu (p-p 4.00-4.02). The +9 seen on held-still neutrons does not act on a circling pair.

**Is it the ambient field that turns it?** Mathis: the ambient charge field spins the nucleus up (graphene.pdf, nuclear.pdf), and wind blown through a still fan starts it turning (solidlight.pdf). Our ambient field has no
stream, so that was missing. Frozen tests with a stream along the axis (`CFM_D_WIND`) and neutrons pitched like fan blades are running (tc91/q91h.sh, ISABELLE queue93). The stream alone, 0.1 c past upright
neutrons (q91_h1), gives no torque: -0.4 +/- 3.5. The pitch and the stream speeds are choices, not from Mathis; he has the alpha's neutrons level with the protons (atmo2.pdf).

**Fan test: a stream does push pitched neutrons round, but that cannot keep spinning neutrons circling** (frozen, radius 6, neutrons at r 1.5, opening 0.465, 1200 tu each; torque about the axis per neutron):

| pitch | stream along z, c | seed | torque | run |
|---|---|---|---|---|
| 0 | +0.1 | 1 | -0.4 +/- 3.5 | q91_h1 |
| 30 deg | 0 | 1 | -0.1 +/- 3.6 | q91_h2 |
| 30 deg | +0.1 | 1 | -402.5 +/- 3.2 | q91_h3 |
| 30 deg | +0.02 | 1 | -78.9 +/- 3.8 | q91_h4 |
| 30 deg | +0.02 | 2 | -75.4 +/- 3.5 | q93_1 |
| 30 deg | -0.02 | 1 | +69.6 +/- 3.4 | q93_2 |
| -30 deg | +0.02 | 1 | +80.7 +/- 3.6 | q93_3 |
| 10 deg | +0.1 | 1 | -153.8 +/- 2.8 | q93_4 |

It needs both pitch and stream, reverses with either, and goes as the stream speed (about 4000 per c at 30 deg) and as sin x cos of the pitch (10 deg predicted 159). Against the drag of about 28 a stream of 0.007 c would do.
Three reasons it does not solve the fading (worked out, not run):

- **The pitch does not go round with the neutron.** Its own spin holds its axis fixed in space, so half a turn later the same axis is pitched the other way and the push is reversed: zero over a full turn. To carry the pitch
  round the axis must turn once per circle, which takes a torque of about spin x rate x sin(pitch) = 1.4e7 x 1.9e-3 x 0.5 = 1.3e4 at 16 x; the field gives 14-30.
- **The stream carries the alpha off.** At 0.02 c the four bodies feel about 900 along z together, enough to bring a free 16 x alpha to the stream's speed in about 10000 tu, as fast as the circling fades.
- **It pulls at the sandwich.** At 0.02 c the neutrons are pushed harder (+306) than the lower proton (+259), which then lags. Equal near 0.014 c, so only weaker streams leave it closed.

**Where this leaves the He4.** Nothing found renews the circling: not the protons, not a stream. How much that matters depends on the mass. Scaling the drag time up to Mathis's recycling rate (19 x its mass per second, fine3.pdf;
1/19 s) makes the bodies about 1.4e17 x the light ones, and with the circling period going as sqrt(mass) the pair would make about 1e9 turns before fading. The drive needed goes as 1/sqrt(mass), 4e8 x less than for
light bodies, far below what these runs can measure (+/- 1). So whether a real alpha keeps circling cannot be decided at the masses we can run. This is an extrapolation from masses of 1-64 x.
Running: at rest 64 x (tc91/q91i.sh, the missing comparison) and a second long run, opening 0.465, seed 2, 12000 tu (ISABELLE queue94).

**Missing mechanic: the protons' output carries no swirl** (found 2026-12-27 from the user's question whether the protons can really spin above and below neutrons that sit still). With the release rule in use since §15.29
(`MazeSpeed::EjectSurface`, dsmc_move.wgsl `maze_contact`) a photon leaves the proton straight out from the surface: `v_out = out_w`. The surface's own motion, the `cross(om, ..)` term of the older rule, is dropped. The spin of
the body is also a fixed number; the field's torque along its axis is recorded but not applied. So a proton does not push the neutrons round, whatever its spin, and the results "the protons do not drive the
circling" and "nothing renews it" hold **only for this release rule**. Mathis has the opposite: "The equatorial charge is released by the protons on their own equators like a spinning lawn sprinkler" (graphene.pdf).
Built and being tested: §15.92.

### 15.92 The sprinkler: the protons' output carries the motion of their spinning surface (2026-12-27)

**Rule** (`CFM_D_SWIRL=k`, `RoughParams::maze_swirl`, default 0 = off; `maze_contact` in dsmc_move.wgsl). An escaped (equatorial) photon leaves with the outward direction plus the outer surface's own velocity where it leaves:
v = out + k x s x (axis x out), brought back to c. s is the outer spin's signed equatorial speed (level-12 sign x speed), the number the neutrons' deflection already uses. The photon's own spin is not changed.
Polar releases (the neutrons' output) are left as they were. The body takes the recoil.

**Size, not a choice:** k = 1, s = 1. Mathis: the proton's "outer or z-spin is already at c" (bottom.pdf), its field "is emitted at a tangent" (elecpro.html), the sprinkler (graphene.pdf, stack.html). So at the equator a photon
leaves at 45 deg between straight out and along the spin.

**Checks.** k = 0 prints the same 125 lines as cfm91 (12 tu frozen run). k = 1, same run: torque per neutron about +400 in the sense of the proton spin (it was 0 +/- 100), against a drag of about 28.

**What it costs the proton:** its own spin feels -7100 (it was -10). The spins are fixed numbers here, so they do not slow; a 16 x body spinning freely would stop in about 2000 tu. In Mathis's picture the incoming streams keep the
spin up, "about twice as strong" at the south (bottom.pdf); that is not modelled. So with this rule the drive on the neutrons comes from a spin that is held up by hand.

Running (cfm92, opening 0.465, k = 1): ISABELLE queue95, free, light from rest, 16 x from rest, 16 x circling; ESTELLE tc95/q95e.sh, held-still map with neutrons at r 1, 1.5, 2, 3. The old-rule runs q94_1 and q91_i1
were stopped for these.

**First free run: the circling starts by itself, and does not stop growing** (q95_1, radius 6, light bodies, opening 0.465, k 1, seed 1, neutrons started at rest at r 1, 500 tu):

| t | neutrons at r | r x v, 1e-3 | p-p |
|---|---|---|---|
| 80 | 1.00 | 3.4 | 4.02 |
| 179 | 1.00 | 7.1 | 4.09 |
| 279 | 1.04 | 10.2 | 4.29 |
| 378 | 1.23 | 13.2 | 4.61 |
| 498 | 1.64 | - | 5.05 |

The torque is steady at about +240 per neutron, with the proton spin. r x v passes 7e-3, where the light circling run of §15.91 opened, at t 180, but by then the protons had started to part (4.1 at about t 180), and the
neutrons only left the axis from t 280. After that the field pushed the lower proton in and the upper one hardly, too weakly to bring them back within the run. The neutrons went on spiralling out and were at r 1.6 and still
speeding up at the end. Held still, the torque at r 1.5 is larger than at r 1 (about +580, first five blocks), so moving out does not end it. One seed; the 16 x runs, one of them already circling, are still going.

**16 x free runs: from rest it opens, already circling it stays shut but the neutrons leave** (q95_2, q95_3, radius 6, opening 0.465, k 1, seed 1, 1500 tu each):

| run | t | neutrons at r | r x v, 1e-3 | push in on the protons (mean) | p-p |
|---|---|---|---|---|---|
| from rest | 480 | 1.00 | 1.3 | -25 | 4.03 |
| | 768 | 1.00 | 2.1 | -33 | 4.10 |
| | 1056 | 1.06 | 2.8 | -31 | 4.25 |
| | 1344 | 1.25 | 3.5 | +51 | 4.39 |
| circling, r 1.5 | 480 | 1.7 | 6.5 | +109 | 4.00 |
| | 960 | 2.6 | 9.6 | +94 | 3.79 |
| | 1440 | 4.2 | - | about +110 | 3.20 |

From rest the circling builds up evenly (torque +284 per neutron) but too late: the protons are already 4.10 apart when the neutrons leave the axis. Once the neutrons pass r 1.1 the push on the protons turns inward, as in §15.91,
but at t 1440 they were still moving apart. Started circling, the protons are pressed in the whole time and come closer (3.2), but the neutrons spiral out without stopping: r 4.2 at the end. So the full push starts the circling
and then takes the alpha apart by the neutrons.

**Held-still map** (tc95/q95e.sh, k 1, protons at z 2, 600 tu each):

| neutrons at r | sideways torque per neutron | sideways force (torque / r) | inward force on a neutron | inward push on the protons |
|---|---|---|---|---|
| 1.0 | +308 +/- 4 | 308 | 482 | +25 / -30 |
| 1.5 | +565 +/- 7 | 376 | 597 | +126 / +85 |
| 2.0 | +762 +/- 6 | 381 | 452 | +111 / +87 |
| 3.0 | +901 +/- 11 | 300 | 107 | +98 / +63 |

The sideways force changes little with distance (300 to 380), so nothing in the field ends the spin-up, while the inward hold on a neutron drops to about a quarter between r 2 and 3.

**The full push cannot pay for itself.** Each proton gives away 7060 of spin per unit time through its output. The photons' own spin brings in 0 (the photon spin torque line prints +0.00 and -0.03). A proton that had to earn its
spin would slow down until what goes out equals what comes in. Mathis says there is such a balance but gives no number: spin and through-charge feed each other "up to some calculable maximum, at which point it stabilizes"
(pole.pdf); the ambient stream supplies the spin (bottom.pdf); a nucleus "will be given spin by the charge field" (nuclear.pdf). So k = 1 with a spin held by hand overstates the lasting push, by how much is not known.

**Balance estimate.** Sideways force about 380 k; drag about 8240 v (from the 16 x fading time of 13,600 tu, §15.91). They cancel at v = 0.046 k, whatever the distance. A circle at r needs mass x v^2 = inward force x r, which is
482 at r 1, 895 at r 1.5, 904 at r 2 and 320 at r 3: it grows out to about 1.5, is flat to 2 and then falls. So a steady circle that corrects itself should exist only for r between about 1 and 1.5. For light bodies (7e6) that is v 0.0083 to 0.0113,
or k about 0.18 to 0.24; for 16 x about a quarter of that.

**This is tuned, not derived**: k is picked so that push and drag cancel, and the right k goes down with the body mass, which has no source. What the runs can show is whether a steady circle that corrects itself exists at all.

Running (cfm92, light, opening 0.465, circling start r 1.3, v 0.0101, 3000 tu = 3 fading times). Expected before the runs: ISABELLE queue96, k 0.21 seeds 1 and 2 (settles), k 0.10 (fades and opens), k 0.35 (spirals out); ESTELLE
tc96/q96e.sh, radius 8, k 0.26 (just too strong), 0.16 (just too weak), 0 (fades and opens).

**Balance runs: as expected, a push of 0.21 holds and pushes either side do not** (q96, light bodies, opening 0.465, circling start r 1.3, 3000 tu; the range 0.18 to 0.24 was written down before the runs):

| push k | PC, seed | expected | seen |
|---|---|---|---|
| 0 | ESTELLE, 1 | fades, opens | faded fastest; past 4.1 at t 504, 5.0 at 792 |
| 0.10 | ISABELLE, 1 | fades, opens | faded; protons past 4.1 at t 792, 5.0 at 1056 |
| 0.16 | ESTELLE, 1 | fades, opens | faded more slowly; past 4.1 at t 1224, 5.0 at 1608 |
| 0.21 | ISABELLE, 1 | settles | closed all 3000 tu, neutrons at r 1.23 to 1.31, but looser at the end: p-p 4.14 from t 2850 |
| 0.21 | ISABELLE, 2 | settles | closed all 3000 tu, neutrons at r 1.20 to 1.27, p-p 4.03 at the end |
| 0.26 | ESTELLE, 1 | spirals out | neutrons at r 2 by t 2000, 4 by 2450 |
| 0.35 | ISABELLE, 1 | spirals out | neutrons at r 2 by t 750, 3.2 by 1030 |

At 0.21 the neutrons keep a speed of 0.0100 to 0.0105 (estimate 0.0097) and the protons stay pressed in at +60 to +80. Without any push the circling of light bodies fades by a factor of about 20 in this time. These are the first free
light He4 runs to stay closed for 3000 tu.

**What this does not show.** (1) r x v still drifts down a little (13.3 to 12.7e-3 and 13.1 to 12.2e-3), so whether it has levelled off is open. (2) In seed 1 the protons had wandered 0.2 off the axis by the end and stood
at 4.14; it was not opening further when the run stopped, but nothing shows it would close. (3) All runs began near the balance, so a return from outside has not been seen. (4) k is still tuned; 0.16 is too weak and
0.26 too strong, so in a real alpha the push would have to set itself.

Running: ISABELLE queue97: 16 x at the matching push 0.0525 (a quarter), 6000 tu, seeds 1 and 2; light at 0.21 started below (r x v 10.2e-3) and above (16e-3) the balance, 3000 tu. If the circle corrects itself both come to about
12.5e-3. ESTELLE tc97/q97e.sh: light at 0.21, 6000 tu, seeds 1 and 2.

**Long runs at the balance: the heavy one holds, the light ones do not** (q97, 6000 tu asked):

| run | result |
|---|---|
| 16 x, k 0.0525, ISABELLE, seed 1 | closed all 6000 tu, p-p 4.00 throughout, neutrons at r 1.26 to 1.37 and circling steadily (r x v 3.32 to 3.50e-3, creeping up) |
| light, k 0.21, ESTELLE (radius 8), seed 1 | past 4.1 at t 1776, 5.0 at 2376 |
| light, k 0.21, ESTELLE (radius 8), seed 2 | past 4.1 at t 1872, 5.0 at 2208 |
| light, k 0.21, ISABELLE, started below the balance (r x v 10.2e-3) | did not climb: flat at 10.2 to 1000 tu, then faded; past 4.1 at t 912 (still running at t 1500) |

So the light result above (closed for 3000 tu) is a delay, not a hold: with the push the ESTELLE setting opens at about 1800 tu instead of 500. **The circle hardly corrects itself**: a start at 10.2 stays there. The estimate explains it:
the push is weaker closer in, so the speed at which push and drag cancel falls with r in almost the same way as the speed a circle needs. The start above the balance is still to come.

**How the light ones fail.** The protons wander off the axis first, in opposite directions, while the neutrons are still circling normally (q97_e seed 1: 0.27 at t 936, 0.36 at t 1872 when p-p was 4.34). There is a pull back: from the
free runs (tc98/wander.py, closed rows) the force on a proton per unit of shift is

| run | both protons shifted the same way | shifted opposite ways |
|---|---|---|
| light, radius 6, seeds 1, 2 | -323 +/- 30, -359 +/- 53 | -114 +/- 28, -106 +/- 23 |
| 16 x, radius 6 | -251 +/- 51 | -118 +/- 28 |
| light, radius 8 (forces 2.35 x smaller), seeds 1, 2 | -122 +/- 24, -113 +/- 18 | -58 +/- 15, -75 +/- 25 |

Errors are from the scatter of the rows, which are not all independent, so they are too small.

**Reading (not yet tested): jostling.** The photons arrive one by one, so a proton is shaken at random, held by this weak pull and slowed by the drag. In such a trap the size of the wander does not depend on the body's mass, only how fast
it is reached (the fading time: 970 tu light, 13,600 tu 16 x), and it shrinks as 1 over the square root of the number of photons. That fits two things: radius 8 (2.35 x fewer photons) wanders more and opens sooner than radius 6, and
the 16 x body has wandered only 0.07 after 6000 tu, less than half a fading time. **So the 16 x run is not proof of a lasting hold**; it may only be slower.

How strongly a real alpha is jostled depends on the number of photons in the space of a proton, which is not settled here.

Running: ESTELLE tc98/q98e.sh (frozen, protons shifted 0.4, both modes, along and across the neutron line), then q98f.sh (16 x at radius 8, 6000 tu, two seeds). ISABELLE after queue97, queue98: light alphas with 1.725 x the photons (radius
5, n_a 13800, bodies scaled by the same factor so only the noise changes), two seeds, and the usual setting for 6000 tu. If jostling is the cause the denser ones last clearly longer.

**Held off the axis: the pull back is real, and the press between the protons is lost** (tc98/q98e.sh, frozen, light setting at radius 6, k 0.21, neutrons at r 1.3 on x, protons 0.4 off, 600 tu each, seed 1; tc98/spring.py):

| protons shifted | direction | force back per unit of shift | push in on the lower / upper proton |
|---|---|---|---|
| opposite ways | towards the neutrons (x) | -122 | -49 / -56 (outward) |
| opposite ways | across (y) | -96 | +91 / +59 |
| same way | towards the neutrons (x) | -162 | -19 / -26 (outward) |
| same way | across (y) | -361 | +100 / +72 |

Errors about +/-7 (opposite) and +/-12 (same), from the 50 tu blocks of the x force. Averaged over x and y: -109 opposite and -262 same, against -106 to -118 and -251 to -359 in the free runs at radius 6. So the pull back read from the free runs is confirmed.

New here: a proton that moves towards a neutron is pushed outward along the axis. Averaged over the two directions the push in is about +11 for opposite shifts of 0.4. Unshifted it was about +105 with the neutrons at r 1.5 and k 1; the like-for-like case
(r 1.3, k 0.21) is queued. So a sideways shift of about 0.4 leaves nothing to hold the protons together, which fits the light runs passing 4.1 with shifts near 0.3. It is the same rule as before (§15.91, the press needs the
neutrons beyond r about 1.1), counted from each proton's own axis.

**Jostling explains the usual wander, not the large ones** (tc98/jostle.py; expected from the measured noise, pull and drag, no fitting; opposite shift, rms):

| run | expected | seen early (to 900 tu) | seen later, while closed |
|---|---|---|---|
| light, radius 6, seeds 1, 2 | 0.05 | 0.05, 0.03 | 0.03 then 0.12; 0.07 then 0.06 |
| 16 x, radius 6 | 0.03 | 0.01 | 0.03 then 0.05 |
| light, radius 8, seeds 1, 2 | 0.07 | 0.10, 0.06 | 0.22; 0.12 |

The size and the dependence on photon count come out about right, but the runs that open reach 0.2 to 0.3, about 3 times the expected rms, which random jostling alone should almost never do. So something else makes a shift grow. Not included in the estimate: the
contacts between protons and neutrons (absent in frozen runs), tilts of the axes, and any weakening of the pull at larger shifts. Which one it is has not been tested.

**Started above the balance** (q97_3, r x v 16e-3, neutrons at r 1.45, k 0.21, light, radius 6, seed 1): closed all 3000 tu, push in +78 to +95 almost throughout, r x v drifting slowly down (16.3 to 15.1e-3). The low start ended open: past 5.0 at t 1584.
So starts at 13 and 16 both stay near where they began and the 10.2 one opens: a band of circles that work, with little self-correction. This run too was loosening at the end (p-p up to 4.10, opposite shift up to 0.2).

Running or queued: ESTELLE tc98/q98f.sh as above, then tc99/q99e.sh (frozen: neutrons at r 1.6, protons shifted 0.4 opposite ways along x and y, and unshifted at r 1.6 and 1.3). If the wider circle keeps the press when the protons are off the
axis, it should outlast r 1.3. ISABELLE after queue98, queue99: the wider start for 6000 tu, seed 2.

**The 16 x run repeats** (q97_4, k 0.0525, seed 2, 6000 tu): closed throughout, p-p 4.00 (briefly 4.02), neutrons at r 1.20 to 1.45, r x v steady at 3.35 to 3.42e-3 (no upward creep this time), opposite shift 0.03 or less. So two seeds of two.
6000 tu is still under half of the 16 x fading time (13,600 tu), so this does not yet separate a lasting hold from a slow one.

**More photons do not make it last clearly longer** (q98_1-3, light, k 0.21, r 1.3, 6000 tu asked; dense = 1.725 x the photons, radius 5, bodies scaled to match):

| run | p-p past 4.1 at | past 5.0 at | opposite shift when p-p passed 4.1 |
|---|---|---|---|
| usual, seed 1 | 2808 | 3408 | 0.18 |
| dense, seed 1 | 3816 | 4272 | about 0.03 |
| dense, seed 2 | 2040 | 2736 | about 0.04 |

The dense protons do wander less, as expected, and it opens all the same, before any large sideways shift. So photon jostling is not what opens it, and the sideways slip is not needed either. In the dense runs the circle also faded somewhat
(r x v 13.1 to about 11.5e-3, r to 1.16, close to the 1.1 where the press ends), so k 0.21 is a little weak there.

**What all of them share: growing bounces** (tc98/tilt.py). The protons rest on the neutrons, pressed in with about +70 to +110, and bounce there. In every run, light or heavy, the contacts get rarer while the average distance creeps up: usual, seed 1: 69 contact
steps in the first 288 tu, 16-28 around 1500, 4 at 2880, with p-p 4.000, 4.03, 4.10. A bounce that takes longer to come back down is a higher bounce, so the bouncing gains energy, against a steady push in, until it leaves the range of the push.

Where the energy could come from: photon noise with the measured drag gives a mean bounce height of only about 0.01 in p-p (noise energy about 0.5 per direction), which is the size seen early on, not later. The circling neutrons carry about 360 each and the sprinkler keeps refilling them;
contacts are fully bouncy, so they can pass this on to the protons. Opening takes something like 40. The path is not shown directly; it is the reading that fits.

**The heavy runs are no exception.** They creep in the same way (contact steps per 600 tu 126 falling to 20, p-p 4.004; at radius 8 80 falling to 16, p-p 4.02). At 16 x the mass everything moves 4 x slower, so their 6000 tu are worth 1500 of the light runs, and at 1500 all the light radius 6
runs at this push and circle were closed too. **So the heavy runs say nothing yet in favour of a lasting hold.** (q98_f, 16 x at radius 8, seed 1: closed 6000 tu, largest opposite shift 0.05; seed 2 the same: closed 6000 tu, contact steps per 600 tu 83 falling to 15, p-p 4.015.)

Test queued: contacts that give back half the closing speed (`CFM_D_BOUNCE=0.5`), everything else the same; ISABELLE queue100 (radius 6, seeds 1, 2) and ESTELLE tc100/q100e.sh (radius 8, seeds 1, 2), 6000 tu. If the growing bounces open the alpha, these stay at p-p
about 4.01 and outlast the bouncy ones clearly (2808 at radius 6 seed 1; 1776 and 1872 at radius 8). **A test of the cause only, not a proposed rule**: hof.pdf says that with charge included collisions should be elastic (§15.90). If it is the cause, the lost energy has to go
somewhere real, such as the charge field between the bodies.

**The wider circle lasts longest of the light runs so far** (q99_1, start r 1.5, v 0.0107, k 0.21, seed 2, 6000 tu): past 4.1 at t 5664, never past 4.2 by 6000. The r 1.3 starts at radius 6 passed 4.1 at 2808 (usual) and at 3816 and 2040 (dense). But it was on its way out:

| t (600 tu blocks) | p-p | neutrons at r | push in | contact steps |
|---|---|---|---|---|
| to 600 | 4.004 | 1.45 | +88 | 126 |
| to 3000 | 4.042 | 1.36 | +80 | 40 |
| to 5400 | 4.077 | 1.26 | +61 | 24 |

The bounces grow here too, and the circle shrinks slowly (r x v 16 to 12.4e-3), so the push fades with it. A wider circle buys time by starting further from the r 1.1 edge; it does not stop either drift. One seed, and not the same seed as the r 1.3 run to 6000 tu.

**With the wider circle the press survives a sideways slip** (tc99/q99e.sh, frozen, k 0.21, seed 1, protons shifted 0.4 opposite ways; push in = mean of the two protons):

| neutrons at r | unshifted | shifted towards the neutrons (x) | shifted across (y) | mean of x and y | sideways pull back per unit (x, y) |
|---|---|---|---|---|---|
| 1.3 | +80 | -52 | +75 | +11 | 122, 96 |
| 1.6 | +92 | +65 | +82 | +74 | 51, 89 |

At r 1.3 a shift of 0.4 brings a proton's axis to 0.9 from a neutron, at r 1.6 to 1.2: the rule of about 1.1 (§15.91) holds counted from each proton's axis. So the wider circle keeps four fifths of its press where the narrow one loses nearly all of it, though it pulls
the protons back sideways more weakly. That is a reason for q99_1 to last longer. It does nothing about the growing bounces.

**Softer contacts stop the growing bounces; one of the runs opens anyway, sideways** (tc100, light, k 0.21, r 1.3, contacts give back half the closing speed; bouncy runs for comparison):

| run | p-p past 4.1 at | contact steps, first 600 tu to last block | opposite shift, largest listed while closed |
|---|---|---|---|
| radius 6, seed 1, soft | never (6000 tu) | 1335 to 627 | 0.21 |
| radius 6, seed 1, bouncy (q98_2) | 2808 | falling to a few | 0.18 |
| radius 6, seed 2, soft | never (6000 tu; highest just under 4.1) | 1025 to 467 | 0.27 |
| radius 8, seed 1, soft | **1632** | 465 to 270 (at 1800) | 0.23 to 0.28 |
| radius 8, seed 1, bouncy (q97_e) | 1776 | 92 to 33 | 0.27 |
| radius 8, seed 2, soft | never (6000 tu), but sliding off at the end, see below | 659 to 492 | 0.19 |
| radius 8, seed 2, bouncy (q97_e) | 1872 | 106 to 29 | 0.16 |

The written prediction was that all four stay near 4.01 and clearly outlast the bouncy ones. It holds for both radius 6 runs and, by p-p, for radius 8 seed 2, and fails for radius 8 seed 1. In that run the bounces did not grow (p-p 4.02 to 4.04 to t 1500), but the
protons slid opposite ways, steadily, 0.09 at 1150 to 0.27 at 1560. One proton's axis came within 0.77 of a neutron, the push in went from about +25 to -17, and p-p then left. That is the r ~1.1 rule again.

So there are at least two ways out: growing bounces (removed here) and a sideways slip (not removed). The slip does not need the bounces. The sideways wander also grows slowly in the closed radius 6 runs (same way 0.02 to 0.3-0.5, opposite 0.04 to 0.2), so they are not shown to hold for ever either.
Radius 8 has fewer photons for the same push and may slip more easily; one seed does not show it. The circle itself stayed put (r x v 13.1e-3 throughout at radius 6).

Next: the wider circle, which keeps its press through a 0.4 slip, together with soft contacts. ISABELLE queue101 (radius 6, seeds 2, 1, 12000 tu), ESTELLE tc101/q101e.sh (radius 8, soft seeds 1, 2, then bouncy seed 1 as the comparison, 6000 tu). Expected if these are the only two ways
out: closed throughout. Soft contacts remain a test only (hof.pdf: elastic).

**A third way out: the two pairs slide off each other** (radius 8, seed 2, soft; tc101/slip.py). p-p stayed at 3.98 to 4.03 to the end, but the proton pair moved off the centre of the neutron pair, both protons the same way, at a growing speed: 0.25 at t 5400, 0.31 at 5690, 0.54 at 5830,
0.99 at 5976, when the run ended. Neutrons 3.2 apart by then, both protons still pressed in (+33) and near one neutron (1.2). It was on its way out, so this run did not hold for good either; the p-p distance alone does not show it.

The same shift is also larger in the soft radius 6 runs (seed 1 up to 0.51, then back to 0.2-0.3; seed 2 up to 0.31) than in the bouncy wide run to 6000 (q99_1, 0.14 or less from t 4000). Contacts that lose energy may feed it: loss in contact with a circling partner can drive a sideways whirl. Not shown, since the circle
size differs too. The tc101 runs compare it directly at radius 8: wide and soft against wide and bouncy, seed 1. Judge every run from here on by the pair shift as well as p-p.

**Wide circle with soft contacts opens too: the expectation above was wrong** (q101_1, radius 6, r 1.5, k 0.21, bounce 0.5, seed 2, 12000 tu asked): past 4.1 at t 5328, 4.5 at 5616, 5.0 at 5808. The bouncy run with the same start and seed (q99_1) passed 4.1 at 5664, so with the wide circle soft contacts gain
nothing. The opposite shift grew steadily, 0.04, 0.19, 0.26, 0.34 (rms by quarter), and p-p crept up along with it (4.000 to 4.12), with tilts growing to 2-3 deg.

**The sideways slips are a slow whirl** (tc101/whirl.py). In the long light runs the shifts are not a random wander: they circle, mostly the same way as the neutrons, and grow.

| run (light, k 0.21) | shift | rms size by quarter | circles at (deg/100 tu) | free swing | neutrons go round at |
|---|---|---|---|---|---|
| radius 6, r 1.3, soft, seed 1 | together | 0.06 0.15 0.25 0.39 | +35 | 37 | 46 |
| radius 6, r 1.3, soft, seed 2 | together | 0.10 0.07 0.15 0.28 | +34 | 38 | 47 |
| radius 8, r 1.3, soft, seed 2 | together | 0.07 0.17 0.29 0.46 | +27 | 35 | 44 |
| radius 6, r 1.5, soft, seed 2 | together | 0.12 0.16 0.21 0.28 | +29 | 36 | 43 |
| radius 6, r 1.5, soft, seed 2 | opposite | 0.04 0.19 0.26 0.34 | +18 | 20 | 43 |

"Together" = both protons against the neutron pair; "opposite" = the protons against each other. Free swing = from the measured pull back and the mass.

Reading (textbook rotor whirl, not yet shown to be the whole story): the spin push and the drag together act like a medium turning at the neutrons' rate. Such a medium calms any swing faster than itself and feeds any slower one that goes round the same way. Both swings here are slower than the circle (20 and 36 against 43-47).
Mass does not change that order, since both rates scale the same way with it; a heavier alpha only does everything later. A wider circle turns a little slower, but its pull back is weaker as well. **If so, this alpha cannot hold for good on its present forces, however well it starts**: it needs a stiffer
sideways hold (swing faster than the circle), or something that calms the swing.

Evidence for and against: in the frozen runs (tc98/spring.py) protons shifted together by 0.4 are pushed round at about 58 per unit (74 and 41), against a drag of about 50 at the free swing rate: slightly more push than drag, so slow growth. For opposite shifts it is about 12 (31 and -6) against 33, so
the photons alone should calm that one, yet it grew here; not explained (contacts and tilts are not in it). In the free runs the leftover push after drag is positive for the together shift in all ten light runs at k 0.21 but mostly within its error (e.g. +26 +/- 18, +71 +/- 27, +32 +/- 19). Heavy runs without the spin push lean the other way
(-11 to -162, errors 32 to 112).

Test queued: ISABELLE queue102, frozen as tc98: protons shifted together and opposite with the spin push off, and together at r 1.6 with it on. If the push round vanishes at k 0, the spin push is what drives the whirl.

**All wide circle runs together** (light, k 0.21, start r 1.5; "ends" = p-p past 4.1, or the pairs more than 1 apart sideways):

| run | contacts | ends at | how |
|---|---|---|---|
| radius 6, seed 1 (q101_2, 12000 tu asked) | soft | 7680 (past 4.5 at 9144) | shifts grow, together 0.11 to 0.46 by quarter |
| radius 6, seed 2 (q101_1) | soft | 5328 | opposite shift |
| radius 6, seed 2 (q99_1) | bouncy | 5664 | bounces |
| radius 8, seed 1 (q101_e) | soft | **not in 6000** | shifts stay 0.12 to 0.22, p-p 4.02 at the end |
| radius 8, seed 2 (q101_e) | soft | about 3500 | the pairs slide off each other; the neutrons leave and the protons fall together |
| radius 8, seed 1 (q101_e) | bouncy | 1728 (past 4.5 at 3696) | bounces and shifts |

At radius 8 seed 1 soft contacts clearly outlast bouncy ones; at radius 6 seed 2 they do not. The wide, soft runs are the longest-lived so far, between 3500 and 7700 and one past 6000, but none is shown to hold for good. The seed matters as much as the setting. The slide off (third way out) is not caused by soft contacts alone: the bouncy
run reached 0.58 together too.

**The spin push does drive the together whirl** (ISABELLE queue102, tc102/across.py; frozen, protons shifted 0.4; per unit shift, mean of the x and y shifts; errors about 10):

| shift | neutrons at r | spin push | pull back | push round | drag at the swing rate |
|---|---|---|---|---|---|
| together | 1.3 | 0.21 | 262 | +58 | 50 |
| together | 1.3 | off | 244 | +19 | 48 |
| together | 1.6 | 0.21 | 112 (x -81, y +305) | +40 | 33 |

With the push off the push round is well under the drag, so the whirl should die; with it on it is a little over, so it grows slowly. That is the rotor whirl reading for the together shift. For opposite shifts, moved along x, the push round is the same with and without the spin push (+29 and +31), so it does not
drive those, and their growth stays unexplained. New at r 1.6: a proton pair shifted towards a neutron is pushed further that way (-81), so the wide circle has less sideways hold in this direction, which fits the slide off at radius 8.

The last held run (opposite, shifted along y, push off) completes it: push round -24, against -6 with the push. Mean of x and y for the opposite shift: +2 without the spin push, +12 with it, both well under the drag of about 33. So the photon forces should calm an opposite slip in either case; what makes it grow in the free runs
is something the frozen runs leave out (contacts, tilts, or its coupling to the other motions).

Test running: the spin push at 0.16 instead of 0.21 (push round about 49 by the straight line between the two, no more than the drag), wide circle, soft contacts: ESTELLE tc103/q103e.sh (radius 8, seeds 2, 1), ISABELLE queue103 (radius 6, seeds 2, 1, 12000 tu). Expected: the together shift no longer grows, but the circle fades (0.21 was
the balance), so the alpha still opens later, by the circle shrinking to about 1.1.

What Mathis says about the sideways hold: stack.html has the neutrons as posts that keep the proton disks from turning, held by their own spin, with the pair pressed together by outside pressure; oxygen.pdf has the alpha spinning as a whole; atmo2.pdf has weaker charge channels running through the neutrons' poles parallel to the main axis.
None of these gives a sideways spring as a number.

**The weaker push is worse: the circle shrinks and the alpha opens two to four times sooner, in all four runs** (tc103, light, k 0.16, wide, soft):

| run | p-p past 4.1 at, k 0.16 | same start and seed at k 0.21 | neutron circle, r near t 600 and t 1800 | together shift, rms by quarter while closed |
|---|---|---|---|---|
| radius 6, seed 2 (q103_1) | 1680 | 5328 | 1.30, 1.07 | 0.06 0.12 0.07 0.11 |
| radius 6, seed 1 (q103_2) | 2064 | 7680 | 1.32, 1.11 | 0.04 0.03 0.09 0.04 |
| radius 8, seed 2 (q103_e) | 1680 | about 3500 (slid off) | 1.34, 1.22 | 0.02 0.11 0.07 0.13 |
| radius 8, seed 1 (q103_e) | 1680 | not in 6000 | about 1.35, about 1.1 | 0.06 0.09 0.05 0.08 |

In the last run the opposite shift also grew first (0.04 0.11 0.12 0.20 by quarter), so there it may have been the slip together with the smaller circle. At k 0.21 the circle stays between about 1.3 and 1.6 for thousands of tu. At 0.16 it goes from 1.5 to about 1.1-1.2 within 1800 tu, a neutron comes within about 1.1 of the proton axis, and the press goes: the way out written down beforehand. The together shift does
not clearly grow in three of the four runs (as expected), and grows a little in the fourth; the runs are too short to call the whirl stopped. So the push has to nearly balance the drag to keep the circle, and at that strength it also feeds the together whirl. Turning the push down is not a way to a lasting alpha.

Test running: the same wide, soft, k 0.21 alphas with every spin axis locked upright (CFM_D_INERTIA=0, CFM_D_LSPIN=0: contacts and photon forces still act, tilting does not). In the k 0.21 runs the tilts grew along with the opposite shift (0 to about 2 deg). Expected if tilts feed the opposite slip: it stays small (under about 0.1),
while the together shift still grows. If the opposite slip grows as before, contacts or the coupling to the other motions are left. ISABELLE queue104 (radius 6, seeds 2, 1, 12000 tu), ESTELLE tc104/q104e.sh (radius 8, seeds 2, 1, 6000 tu, after its last 0.16 run).

**First two locked-axis results (2026-12-29): locking the axes does not stop the slides.** Same starts and seeds as the free-axis runs:

| run | free axes | axes locked | how the locked one ended |
|---|---|---|---|
| radius 8, seed 2 (q104_e) | about 3500 | about 2200 | opposite shift 0.14 at t 1800, 0.34 at 2184, 0.48 at 2568; together shift 0.4 to 1.1; the neutrons left, p-p 2.08 at the end |
| radius 6, seed 2 (q104_1) | 5328 | about 8400 | opposite shift only 0.05-0.18 until 6500, then 0.23 to 0.34; together shift 0.3-0.8 from 2900 on, past 1 at 8450, 3.2 at 8976; both protons slid off the neutron pair side by side, p-p never past 4.06 |

The opposite shift passes the 0.1 written down beforehand in both, so tilting is not the (only) thing that feeds it: contacts, or the coupling to the other motions, are left. One lasted longer than with free axes and one shorter, so whether locking helps at all is not known from two runs. Seed 1 followed the same day, below.

**All four locked-axis runs: no gain from locking.**

| run | free axes | axes locked | how the locked one ended |
|---|---|---|---|
| radius 6, seed 1 (q104_2) | 7680 | about 4700 | p-p past 4.1 at 4680, 4.5 at 5112, 5 at 5496; opposite shift 0.35 at 3600, 0.97 at 5424; together 0.2-0.5 |
| radius 8, seed 1 (q104_e) | closed for all 6000 | about 2500 | both protons slid off the neutrons side by side: together shift 0.6 at 2328, 1.0 at 2520; p-p 2.3 at 3096 |

Three of the four opened sooner with locked axes and one later. So tilting does not cause the slides, and holding the axes straight does not cure them; the slides are in the positions alone (contacts, the photon forces, the circling). The two ways of coming apart are the same as with free axes: opposite slip (protons parted) or together slip (both off the pair to one side).


### 15.93 More than four bodies (2026-12-29)

The engine now takes up to 16 bodies in the Shells and Ball models (`gpu_types::MAX_BODIES`; the old Absorber model stays at 4). Every per-body tally, buffer and shader constant follows from that one number: `gpu_types::body_consts_wgsl` writes the constants that `engine::load` puts in front of the shaders, so
there are no per-body offsets to keep in sync by hand any more. The photon's emitter tag has 5 bits (hard ceiling 31 bodies): the old 3 at flag bits 17-19 plus bits 3-4, which only the Absorber model used. The "inside body" field in c[2] has 5 bits too. The relay channel test (CFM_D_RELAY) still takes 4 bodies at most.

Checks:
- pnnp, free and frozen, 500 steps, old engine (cfm92) against new (cfm93): every printed number the same, push-by-source tables included.
- pnnp plus eight specks (electrons of radius 0.001): the alpha in slots 0-3 against slots 8-11: same forces, torques, collision counts and push by source for each body.
- All 49 GPU gates pass.

**Full helium atom, first test:** pnnp plus two electrons (`CFM_F_PAIR=pnnpee`) just outside the outer poles, with the longest-lived helium settings (wide circle, soft contacts, push 0.21), 300 tu settled and 300 tu free. Electron mass 1/1836 of the proton's. Radius 0.2 (the size used in the hydrogen tests, far too big: 1/1821 of the proton's would be right) and 0.05, because a 0.2 ball nearly covers the 0.222 channel mouth. The question first: do the electrons stay at the outer poles? Only then: does the alpha live longer with them? tc105/q105e.sh (ESTELLE, seed 2, density 3400) and scripts/isabelle/queue105 (seed 1, density 8000), read with tc105/electrons.py. In the harness the electrons do not spin up or tilt, and photons bounce off them.

**Result (2026-12-29): the electrons do not stay, in any of the four runs.** (A run ends when a body is 4.8 from the centre.)

| run | what the electrons did |
|---|---|
| radius 0.2, both seeds and densities | pulled in to contact (r 1.2-1.3), rolled off the pole to the equator within about 50 tu, thrown out to r 2-4; one of the four electrons came back to r 1.25 at 47-69 deg off the pole; ended at 163 (seed 1) and 184 tu (seed 2) |
| radius 0.05, both seeds and densities | blown straight off along the axis (5-7 deg off it at the end with seed 1, 10-21 with seed 2), gone in about 30 tu |

The alpha itself did not notice them in that time. So the long runs with electrons wait. diatom.pdf has the electron too big to go down the hole and therefore circling the pole in the incoming charge, not sitting on it. Next: a map of the force on held electrons round the outer poles of the frozen alpha and of a lone proton (8-12 at once, the first use of the bigger body limit): tc105/q105m.sh, read with mapforce.py. A 300-step trial, not settled, already shows a narrow outward jet on the axis (+35 at radius 0.2, r 1.3, density 1500) and an inward pull 25-45 deg off it (-9 to -15), with a small push toward the equator. Wanted: is there a ring where the pull is inward and the sideways push points back to the pole, and does the field carry an electron round it.

**Force maps (2026-12-29, tc105/q105_m1-m5, everything held, seed 2, 300 tu settled + 300 measured, 8-12 electrons at once).** Away from the proton / toward its equator / round the axis; mean of the north and south sides:

| angle off the pole | alpha, radius 0.2, r 1.3 | lone proton, radius 0.2, r 1.3 | alpha, radius 0.05, r 1.2 |
|---|---|---|---|
| 0 | +35 / +4 / -3 | +114 / +4 / -4 | +15 / 0 / 0 |
| 25 (small: 20) | -22 / +9 / -1 | -23 / +14 / -1 | -1.5 / +0.6 / 0 |
| 45 (small: 50) | -27 / +8 / +5 | -27 / +13 / +3 | -2.0 / +0.6 / 0 |
| 70 (small: 75) | -2 / -6 / +6 | 0 / -5 / +8 | +2.2 / -0.6 / +0.8 |

- On the axis there is a narrow jet that pushes the electron off (gone by 10 deg at radius 0.05). From 10 to 50 deg the electron is pulled in. By 70-75 deg the pull is gone or reversed.
- The sideways push points to the equator up to about 45-50 deg and back to the pole at 70-75, so an electron resting on the proton should settle in a ring about 60 deg off the pole. The equator side of that ring is weak: the pull inward ends close by, which fits the first runs (started on the pole, they arrived with speed and went past). The returning part for the small electron is near the noise (north and south differ by up to 1).
- The field carries a radius 0.2 electron round the axis, mostly far from the pole (+3 to +8 at 45-70 deg). For radius 0.05 this is only clear at 75 deg.
- At r 1.6 (radius 0.05, alpha) the same pattern, weaker: jet +3, pull -0.2 to -1.8, +1.6 at 75 deg.
- The map does not show the circling close to the pole that diatom.pdf describes: near the pole nothing pushes the electron back toward it. per4.pdf puts the electron about 1.5 electron radii from the pole.
- Limits: one seed; the electrons are held and several at once, so they shade each other.

Next: free helium with both electrons started in the ring (58 deg): tc105/q105r.sh (seed 2, density 3400, radius 0.2, 0.1, 0.05, and one from 35 deg) and scripts/isabelle/queue105/q104_3a, 3b (seed 1, density 8000, radius 0.2 and 0.1), up to 600 tu.

**First ring run (radius 0.2, seed 2, q105_r1): the ring did not hold either electron.** Both stayed against the proton at first, slid past 70 deg after about 9 and 21 tu, and were then pushed straight out at up to 0.1 c near 80 deg (tc105/ring.py); one drifted to r 2.95 at 57 deg by t 60, the other reached r 3.7 and beyond. They had 0.03-0.05 c toward the equator when they passed 70 deg.
The push back there (about -6 over 10 deg, 0.2 in distance) can only stop about 0.03-0.04 c at this mass (1620), so the ring is too shallow. Radius 0.1, seed 2 (q105_r2): the same, both past 70 deg by t 15-27 and thrown out near 80 deg. 

**The other ring runs (2026-12-29): the ring holds loosely, for one size, in the denser field.**

| run | density | seed | what the electrons did |
|---|---|---|---|
| radius 0.2 (q105_r1) | 3400 | 2 | left at 9 and 21 tu, not back |
| radius 0.2 (q104_3a) | 8000 | 1 | e4 against the proton at 65-70 deg to t 75, out to r 2.1, **back by itself at t 147 and then at r 1.2, 46-68 deg to the end (267)**; e5 out to r 2.3, back at t 111, held to t 190, then lost, which ended the run |
| radius 0.2, started at 35 deg (q105_r4) | 3400 | 2 | rolled through the ring with 0.04-0.08 c toward the equator, both off the proton by about 27 tu; then **hung at r 3.4-4.6 near the equator for over 300 tu**, wandering, until one passed the limit at about 380 |
| radius 0.1 (q105_r2, q104_3b) | 3400, 8000 | 2, 1 | all four left at 15-30 tu, not back |
| radius 0.05 (q105_r3) | 3400 | 2 | left at about 25 and 60 tu, not back |

- The round-the-axis push of the map is there: both electrons of q104_3a moved round the pole, mostly the same way (e4 about 160 deg in 170 tu, e5 about 70 deg in the 84 tu after it came back).
- So "the ring does not hold" was too quick. Radius 0.2 at density 8000 differs from q105_r1 in density and in seed. Every body is scaled with the density, so the steady forces do the same and only the random knocks are smaller (about 1.5 x). If knocks throw the electrons out of a shallow ring, more photons must hold them longer.
- The long hang in q105_r4 may be a resting distance where the push from the proton has thinned out to match the pull in (elorb.html describes such a balance), or only slow wandering near the edge of the ball (the limit is 4.8 from the centre, the ball ends at 6). Queued to tell them apart: tc105/q105f.sh, a force map at r 1.5-5.25 near the equator in a radius 8 ball (12 held electrons, two arrangements). A resting distance shows as a push out that turns into a pull in with r, at the same r in both arrangements.
- Test running: tc105/q105s.sh, radius 0.2 at density 8000 (seeds 2, 3) and 13800 (radius 5, seeds 1, 2). Knocks are the cause if the time in the ring grows clearly with density over the seeds. Note the run ends when the first electron is lost.

**Would electrons help if something did hold them?** This can be asked without waiting: the frozen shifted alpha of tc98 (protons 0.4 off, neutrons at r 1.3, k 0.21, 600 tu, density 8000, seed 1) again, with one radius 0.2 electron held at r 1.25 on each outer pole. References without electrons: pull back +122 / +96 (opposite, x / y), +162 / +361 (together), errors 5-12, repeats at k 0 within 6 to 29.
A clearly stronger pull back would make a holding mechanism worth looking for; no change would mean electrons of this kind do not steady the alpha. ISABELLE queue105 q104_4a-4d, after the ring runs.

**Held at the poles, electrons do not steady the alpha** (q104_4a-4d against tc98 q98, same density, seed and geometry; tc102/across.py):

| protons shifted 0.4 | pull back without / with electrons | push in on the protons without / with |
|---|---|---|
| opposite ways, x | +122 / +132 | -52 / -64 |
| opposite ways, y | +96 / +80 | +75 / +68 |
| same way, x | +162 / +209 | -22 / -40 |
| same way, y | +361 / +232 | +86 / +72 |

- Opposite shift: 109 without, 106 with (mean of x and y): no change. Same way: 262 against 221, one direction up and one down, so no sign of a stronger hold.
- The push in is lower in all four (by 7 to 18). One pair of runs per case, one seed.
- The neutrons are pulled toward the axis much less: about 505 to 210 (opposite x), 600 to 410 (opposite y), 495 to 215 (same x), 610 to 415 (same y). A radius 0.2 electron on the pole nearly covers the 0.222 channel mouth, so less through-charge is the likely reason (not checked). For circling neutrons a weaker pull means a wider circle.
- This is for electrons ON the poles, where they do not stay by themselves. In the ring they leave the mouth open.

**Denser field (tc105/q105s.sh): the ring holds radius 0.2 electrons, loosely.** Density 8000, seed 2: both electrons were still there at 600 tu, the end of the run. Each drifted out (to r 2.4 and 3.0) and came back by itself, and spent most of the time against the proton at 55-72 deg off the pole, going round the pole at roughly 40-50 deg per 100 tu, the same way in both.
The two runs at density 13800 ended at about 160 and 55 tu, but they say nothing about the knocks: they needed a radius 5 ball, whose limit is 3.8 from the centre, and the electrons were stopped there at distances from which others came back. Third seed at density 8000 (q105_s4): one electron stayed against the proton at 55-69 deg, the other left at about 35 tu and reached the limit at 106.
So at density 8000 the first electron was lost at 267, not within 600, and 106 tu (seeds 1, 2, 3), while the other one was still in place each time. The hold is loose: a single electron can go at any time. Whether density matters is not shown (one seed at 3400). In the long runs below electrons will therefore leave and be sent back; the count tells how often.

**Now the question itself: does helium last longer with its electrons?** Same settings as the longest-lived light alphas (radius 6, density 8000, wide, soft, push 0.21), plus two radius 0.2 electrons started in the ring, up to 12000 tu. New knob CFM_D_ERETURN=1 (cfm95): an electron that reaches the limit is sent back with its outward speed reversed and no longer ends the run, a stand-in for the surroundings supplying a new one; the count is logged. Four-body output is identical to cfm94.

| seed | without electrons | with |
|---|---|---|
| 2 | 5328 (q101_1) | about 1650 (q106_1) |
| 1 | 7680 (q101_2) | about 2000 (q106_2) |
| 3 | about 8300 (q106_e2; added later) | about 2050 (q106_e1) |

Set down beforehand: the lifetimes without electrons already differ by 1.4 x, so only a clear gain in all three pairs would count as help. From the held test no gain is expected.

**Force map farther out (2026-12-29, tc105/q105_f1, f2; seed 2, density 3400, radius 0.2, 85 deg off the pole, 300 tu settled + 600): no resting distance.** Push away from the proton, mean of north and south, in the two arrangements:

| r | 1.50 | 2.25 | 3.00 | 3.75 | 4.50 | 5.25 |
|---|---|---|---|---|---|---|
| f1 | +45 | +16 | +7.5 | +2.9 | +2.8 | +2.1 |
| f2 | +46 | +17 | +7.0 | +2.8 | +1.6 | +1.6 |

- The push is outward at every distance in both; it never turns into a pull. So the long hang of q105_r4 at r 3.4-4.6 was slow wandering in a weak outward push, not a resting place. This is one direction (near the equator) and one seed.
- The field carries the electron round the axis here too: +15 at r 1.5, +4 at 2.25, about +1.6 at 3, +1 at 3.75, then nothing clear.

**First long run with electrons (q106_1, seed 2): helium opened sooner, at about 1650 against 5328 without them.** It opened by the slide of both protons together off the neutron pair: together shift 0.16 at 888, 0.40 at 1320, 0.89 at 1608, 1.96 at 1824, then a neutron reached the limit at 1947 and ended the run. The p-p distance never passed 4.05; it fell below 3.9 from about 1450 as the protons closed in beside the neutrons.
(5328 is when p-p passed 4.1, which this way of opening never shows, so the time here is when the together shift passes 1.) The neutrons' circle widened from n-n 3.0 to 3.8 by 1460 and turned at 28 deg per 100 tu on average (43 without electrons), as the weaker pull to the axis in the held test would suggest.

- By the rule set down above, electrons already fail to count as a help: not every pair gained. One pair does not show that they harm; the other two seeds will say more.
- **The electrons themselves stayed for as long as the helium was whole.** Up to t 1400 neither passed r 3.1, each stayed with its own proton, and they spent 50 and 57 % of the time within r 1.5. The only send-back was at 1918, with the helium already open. (Not so with seed 1, below.)

**Second long run with electrons (q106_2, seed 1): also sooner, about 2000 against 7680, and the same way.** The protons slid off the neutron pair together: shift 0.10 at 888, 0.31 at 1320, 0.62 at 1752, 1.14 at 2040, 4.9 at 2616; ended at 2824. Here the electrons did not stay: they were sent back 53 times, the first at t 276, long before it opened. Whether they stay differs a lot from seed to seed.

The same stretch of all runs while the helium was whole (tc106/early.py, t 24-744):

| run | neutrons' pull to the axis (per unit distance) | circle radius | circling, deg/100 tu |
|---|---|---|---|
| seed 2 without / with | 396 / 347 | 1.46 / 1.56 | 43.3 / 39.9 |
| seed 1 without / with | 397 / 354 | 1.48 / 1.54 | 43.4 / 40.5 |
| seed 3 with | 378 | 1.49 | 42.3 |

- With electrons the pull on the neutrons is 11-12 % lower (errors 1-2 %), the circle wider and slower, in both seeds. The pull per unit distance can also fall because the circle is wider, so cause and effect are not separated here. The pull back on the shifted protons is too noisy in these runs to compare (errors as large as the values).
- All of this is for electrons about 360 times too wide (radius 0.2; Mathis's would be 1/1821), which can shade a good part of the channel mouth. Smaller ones did not stay long enough to test. So: electrons of this size do not help. It says nothing about electrons of the right size.

Queued on ISABELLE (scripts/isabelle/queue107): the held shifted alpha again with each electron held IN THE RING (q107_1-4; references q98 without electrons and q104_4 with them on the poles). Lower pull back or lower pull on the neutrons at the same radius = the electrons themselves weaken the hold. Each electron sits sideways to the shift, on opposite sides for the same-way shifts and on the same side for the opposite ones, so that its own sideways push cancels out of the number wanted.
After that the same helium without electrons with seeds 4 and 5 (q107_5, 6, 12000 tu): every comparison of lifetimes so far (push 0.16, locked axes, electrons) rests on two seeds.

**Third long run with electrons (q106_e1, seed 3): about 2050, the same slide again** (together shift 0.27 at 600, 0.60 at 1944, 0.97 at 2040, 4.55 at 2616; ended at 2644). Electrons were sent back 69 times, all before it opened, the first at 108. So all three runs with electrons opened at 1650-2050 by the protons sliding off together; its partner without electrons is running.

**Held in the ring, the electrons weaken the hold a little** (q107_1-4; seed 1, protons shifted 0.4, neutrons at r 1.3, k 0.21):

| protons shifted | pull back: none / ring / poles | neutrons pulled in: none / ring / poles | push in on the protons: none / ring / poles |
|---|---|---|---|
| opposite ways, x | 122 / 117 / 132 | 506 / 462 / 209 | -52 / -61 / -64 |
| opposite ways, y | 96 / 94 / 80 | 598 / 565 / 409 | +75 / +71 / +68 |
| same way, x | 162 / 131 / 209 | 496 / 462 / 216 | -22 / -34 / -40 |
| same way, y | 361 / 311 / 232 | 601 / 560 / 411 | +86 / +76 / +72 |

- The neutrons are pulled to the axis 6-9 % less at the same radius, in all four. So the electrons themselves cause part of what the free runs show, not only the wider circle.
- The pull back on the same-way shift, the one that fails, is 31 and 50 lower (262 to 221 on average); on the opposite shift there is no change. Errors are about 11 each and repeats have differed by up to 29, so this is likely but not certain.
- A loss of 15 % does not look like enough to cut a lifetime by 3-4. **A second way, estimated and not tested:** an electron resting in the ring is pressed sideways against its proton by about 50 (44-56 in the eight cases), while the proton itself is drawn about 12 toward it, so the pair is pushed about 38 to one side. The electron goes round the pole at roughly 30-50 deg per 100 tu, close to the rate at which the same-way slide swings by itself (about 36). A push that goes round in step makes a swing grow: at mass 7e6 one electron would add about 0.1 in 500 tu.
- **For electrons of the right size:** the pull on an electron near the ring went from about 25 at radius 0.2 to about 1.8 at radius 0.05, close to its area (16 times smaller). At Mathis's size (1/1821) that leaves about 0.0002, against hundreds between the protons and neutrons. In this model a true-size electron at the poles could then neither steady nor disturb the alpha by pushing or shading. This extends a trend measured over a factor 4 in size by another factor 90.

So the electron question is answered as far as this model goes: big ones do harm or at best nothing, true-size ones should not matter. Back to what drives the slide of both protons together.

**Without electrons, seed 4 (q107_5): opens at 6168** (p-p past 4.1; 4.5 at 6504, 5 at 6648), protons slipping opposite ways while p-p grows. So this helium has opened at 5328, 6168 and 7680 (seeds 2, 4, 1), and seed 3 is still closed at 3840. With electrons it was 1650, 2000 and 2050. The two sets do not overlap: large electrons do harm it.

**Without electrons, seed 3 (q106_e2): opens at about 8300, the longest of the four.** The together shift crept up (rms 0.15 near 2700, 0.4 near 6300, 0.95 from 7200 on; past 1 for a while at 7272, back under it at 7488). At about 7950 one neutron then left the plane: r 1.8 to 2.3 by 8184 and to 3.2 by 8424, while dropping 0.6 below the middle.
The together shift passed 1 for good at 8304; ended at 8736. The distance between the protons along the axis stayed under 4.1 to the end, so here too the shift gives the time. The axes stayed nearly upright: largest tilt 2.9 deg before it opened (one neutron), 2.4 deg for a proton.

All four without electrons: 5328, 6168, 7680, about 8300 (seeds 2, 4, 1, 3). All three with: 1650, 2000, 2050. Seed 5 without is running (q107_6). In all four the sideways shifts grew slowly for thousands of tu first; which one wins (opposite or together) differs by seed.

### 15.94 Helium visuals (2026-12-29)

`visuals/helium/`: an interactive 3D page (`helium.html`, built by `build.py` from `template.html`), stills in `stills/`, and a clip made by `shoot.mjs clip` plus ffmpeg (not in git). Stills: `node shoot.mjs stills`; a check that presses every control: `node shoot.mjs check`. It needs the internet for three.js.

- **Measured:** positions and tilts from q101_2 (seed 1, opens at 7680) and q106_1 (with two electrons, opens at about 1650), a record every 24 tu, smoothed between records. The charge flow and density come from a map of the photons averaged round the axis (CFM_D_MAP).
- **Drawn:** the bodies in the washer shape used for contacts (wrong for protons, see §15.97: incoming photons hit the proton's trace; the page text needs the same correction); the spin ten times too slow; at the faster playback speeds spin and flow keep their normal pace. Streaks start in proportion to density times speed, their length goes with the speed, blue is toward the nearest proton and orange away from it. The flow is hidden after opening, where the map no longer applies.
- **The flow map is q107_5m** (ISABELLE, reference/tc107/q107_5m_map.json): the first 600 tu of the free q101_2 helium (seed 1), neutrons circling, 250 snapshots. The first version used tc83 q83_4b (held, neutrons at r 1, lambda 0.9, no spin push).

Net flow in the new map (photon-weighted means, c = 1), old map in brackets:

| where | flow |
|---|---|
| beside the protons (r 1.1-1.6), outward | 0.093 (0.139) |
| same place, round the axis | 0.031 with the protons' spin (0) |
| outer poles (r < 0.6, 3.1-3.6 from the middle), inward | 0.029 (0.030) |
| at the neutrons (r 1-2, within 1 of the middle), round the axis | 0.006 |
| farther out (r 2.5-3.5), round the axis | 0.003 |

- The spin push shows as a swirl right beside the protons and is almost gone one radius farther out. At the neutrons the medium turns at 0.006 on average, about half their own speed (43 deg per 100 tu at r 1.48 = 0.011). The average includes the neutrons' shadows, so this is not a clean measure of the push on them.

### 15.95 Two alphas stacked (2026-12-29)

What has been tried against the slow slides of the lone alpha: softer contacts, a wider circle, a weaker spin push, locked axes, electrons, more photons, 30 degree saucers. None gives a lasting hold. Not tried: a neighbour. Mathis's larger nuclei are stacks of alphas, all spinning the same way, three at most (oxygen.pdf), tied together by the charge streams along their poles (graphene.pdf).
The bigger body limit (§15.93) makes this testable, and it is needed for larger elements in any case.

**First question: do two alphas on one axis draw together at all?** Everything held, radius 8, density 3400 (forces 0.425 x those at density 8000), seed 1, neutrons at r 1.5, push 0.21, 300 tu settled + 600 measured (tc108/q108e.sh, ESTELLE). d = distance between the two facing protons; they touch at 2.

| run | what |
|---|---|
| q108_1 | one alpha alone, centred at z -3.15: the reference, off-centre in the ball like the lower one of the pair |
| q108_2 | two alphas, d 2.3, neutron pairs lined up |
| q108_3 | the same, upper neutron pair turned 90 deg |
| q108_4 | two alphas, d 3.0 |

Read: the force along the axis on each alpha as a whole (sum over its four bodies) minus the reference, and the push in on each proton. Written down beforehand: every proton throws charge out sideways and takes it in at the poles, and two facing protons share one inflow, so the space between them should be thinner and the alphas should draw together. The risk is the other way round: the narrow outward jet found on the axis (§15.93) could hit the neighbour and push it off.
If they attract, the next test shifts one alpha's protons sideways, to see whether the neighbour makes the sideways hold stiffer. If they repel, a stack needs something this model lacks. One seed, and the outer protons are 2.85 from the edge of the ball (2.5 for q108_4, which has no reference of its own).

**First two results, only a hint.** Force along the axis (seed 1, density 3400), + = up:

| body | alone (q108_1) | lower alpha (q108_2) | upper alpha (q108_2) |
|---|---|---|---|
| outer proton | +48 | +42 | -30 |
| neutrons | +1, +3 | +15, +17 | -18, -9 |
| facing proton | -29 | +20 | -12 |
| sum | +23 | **+94** | **-69** |

The two alphas are pushed towards each other, about 80 each, and most of it is the facing protons, which are no longer pushed in towards their own neutrons but towards the neighbour. So the alphas seem to draw together, as hoped, while the inner half of each alpha loses its press. Not yet safe to say: one seed, and **the lone alpha was not where it was meant to be**. The code moves the centre of all bodies to the middle of the ball by default (CFM_D_FIXCOM=1), also when they are held, so q108_1 was measured at the centre and is no reference for an off-centre alpha. Its own sum of +23, which should be zero, shows the size of the noise. q108_3 was cut off by the restart, q108_4 did not run.

**Set to start at midnight, 2026-12-31 00:00.** ESTELLE, held (tc109/q109e.sh, FIXCOM=0): the lone alpha really at z -3.15 (seeds 1, 2) and at -3.5; the crossed stack; d 3.0; d 2.3 seed 2; and both protons of the lower alpha moved 0.3 sideways, with and without a neighbour. ISABELLE, free (queue109, radius 8, neutrons circling, contacts at half, 6000 tu): two stacked alphas, seeds 2, 1, 3; the lone alpha at the same settings, seed 3 (seeds 1 and 2 exist as q101_e: closed for 6000, open at about 3500); and seed 5 of the lone alpha at radius 6 (§15.93).

Written down beforehand: if the draw is real, the off-centre reference sums to about zero and both seeds give 50 or more towards the neighbour. In the free runs the pair should then stay at a facing distance near 2 instead of drifting apart. The neighbour helps only if the stacks outlast the lone alpha at the same seed (3500 for seed 2) and the sideways push on the shifted protons is less outward, or more inward, than without it. It could also harm: the facing protons have lost their press, so the stack may open from the inside.

**Results of the held runs (2026-12-31, ESTELLE): the draw is real.** Force along the axis on a whole alpha, + = up:

| run | lower alpha | upper alpha |
|---|---|---|
| alone at z -3.15, seeds 1, 2 | +13, +11 | |
| alone at z -3.5 | +22 | |
| stack d 2.3, seeds 1, 2 | +94, +96 | -69, -70 |
| stack d 2.3, upper neutrons turned 90 deg | +94 | -81 |
| stack d 3.0 | +64 | -33 |

The lone references are not exactly zero (+11 to +23), but the stacks give 60 to 95 towards the neighbour in every case, as predicted. Taking the reference off, the draw is about 80 to 90 at d 2.3 and about 45 to 55 at d 3.0. How the neutron pairs are turned makes no clear difference.
Sideways: with both protons of the lower alpha 0.3 out of line, the push back on them is -33 in the stack and -25 alone. The difference is no larger than the scatter (protons that are not shifted read up to 11), so the neighbour does not clearly stiffen the sideways hold.

**Results of the free runs (ISABELLE, push 0.21): the pair holds, but each alpha opens sooner than alone.** tc109/stack.py, tc109/drive.py.

| seed | lone alpha (q101_e) | stack | how |
|---|---|---|---|
| 2 | about 3500 | about 1500 to 1750 | upper alpha: protons slide opposite ways past 1 at about 1460, its neutrons leave; the lower one opens at 1752 |
| 1 | over 6000 | about 2000 to 2400 | both: the neutron circle widens, the protons close in on each other (p-p under 3.9 from about 1900 to 2040), then the neutrons leave |

The facing protons went from 2.3 to 2.0 within about 300 tu and stayed there, never 1 or more out of line, up to the end. So two free alphas do bind to each other. The prediction that the neighbour would help the alphas last failed: both stacks opened well before the lone alpha of the same seed. A stack has two alphas that can fail, but that alone does not explain it, since both alphas in both runs were gone by 2400.

**What goes wrong is that the neutrons speed up.** Angular momentum per mass of the circling neutrons (x 1e-3) and radius of their circle, 300 tu means:

| t | lone s1 | lone s2 | stack s1, lower / upper | stack s2, lower / upper |
|---|---|---|---|---|
| 0 | 15.7, r 1.46 | 16.5, r 1.48 | 16.1, 1.43 / 16.2, 1.44 | 16.5, 1.45 / 16.1, 1.42 |
| 900 | 15.6, r 1.43 | 15.7, r 1.46 | 18.3, 1.66 / 17.9, 1.56 | 16.6, 1.46 / 18.1, 1.66 |
| 1500 | 15.7, r 1.49 | 15.8, r 1.50 | 17.8, 1.62 / 20.0, 1.66 | 18.0, 1.63 / opening |
| 2100 | 15.0, r 1.40 | 17.0, r 1.55 | opening / 23.8, 2.22 | |

In all four stacked alphas it climbs to 18 or more before they open; the lone seed 1 never passes 16 and lasts. Lone seed 2 also reached 17.3 with r 1.67 at 2700, shortly before it opened. Past about 1.65 the neutrons are probably too far out to keep the protons apart, which would explain why these then close in on each other (not tested). The push of 0.21 was tuned on the lone alpha, where it balances the drag; in a stack it is too much. Why is not settled: the push along the circle on held neutrons is 44.1 +- 1.1 in the stacks against 42.2 +- 0.8 alone, only a hint, and the drag on moving neutrons may also be smaller next to a second whirl.

**Running (tc110/q110e.sh, ESTELLE, from 04:20 on 12-31):** the same stacks, seeds 2 and 1, with push 0.19. Written down beforehand: if the speeding up is the cause, the angular momentum stays between about 14 and 17 and both stacks outlast their 0.21 runs. If the circle shrinks instead and they open that way, 0.19 is too weak (the lone alpha opened early at 0.16). If they open just as early with the speed in range, the cause is something else. Whatever comes out, a push that has to be retuned for every size of stack is a weakness of the model: a real mechanism should limit itself, for example by fading once the neutrons keep up with the outflow. Still to come on ISABELLE: stack seed 3 and lone seed 3, both at 0.21.

**Later on 12-31: seed 3, and the first run with the weaker push.** Seed 3 at 0.21 goes the other way: the stack opened at about 3200 to 3300 (upper alpha: both protons slide past 1 at 3216; lower: p-p past 4.1 at 3312), the lone alpha already at 1944. So "a stack opens sooner than a lone alpha" holds at seeds 1 and 2 but not at 3:

| seed | lone, 0.21 | stack, 0.21 | stack, 0.19 |
|---|---|---|---|
| 1 | over 6000 | 2000 to 2400 | on ISABELLE (q110_1) |
| 2 | about 3500 | 1500 to 1750 | still together at 3792, then stopped by hand (reboot) |
| 3 | 1944 | 3200 to 3300 | on ISABELLE (q110_2) |

With lives this scattered, three seeds do not show whether a neighbour harms or helps. In the seed 3 stack the angular momentum climbed less (17.9 in the lower alpha at 2400 to 3000, 16.2 at most in the upper before it opened), so speeding up is one way to open, not the only one.
Push 0.19, seed 2 (tc110/q110_e1): the angular momentum stayed at 13.0 to 15.7 in both alphas, as predicted, and the stack was together more than twice as long as at 0.21. It was not perfectly tight: p-p went just past 4.1 for short spells (2064 to 2136, 3336 to 3552, at most 4.13) and came back to 4.06, and the lower circle was down to r 1.19 at the end, so it may have been heading for the other failure, the shrinking circle. The run cannot be resumed; ISABELLE repeats it from the start as q110_3.
The lone alpha at radius 6, seed 5 (§15.93), opened at 6456, so the five seeds there are 5328, 6168, 6456, 7680 and about 8300.

**All three stacks with the weaker push are in (queue110, ISABELLE, 12-31): they last longer, but all open, now the other way.** One rule for every run (tc110/lives.py): an alpha is open from the moment it is never again closed (p-p 3.9 to 4.15, both slides under 1); the life of a run is its first alpha to open. L = angular momentum per mass of that alpha's neutrons over the last 300 tu (x 1e-3), r = the radius of their circle then.

| seed | lone, 0.21 | stack, 0.21 | L, r at the end | stack, 0.19 | L, r at the end |
|---|---|---|---|---|---|
| 1 | over 6000 | 1896 | 20.3, 1.68 | 2736 | 12.0, 1.17 |
| 2 | 3336 | 1032 | 17.8, 1.56 | 3480 | 13.6, 1.28 |
| 2, ESTELLE | | | | over 3792, stopped by hand | 13.1, 1.24 |
| 3 | 1896 | 3192 | 14.3, 1.42 | 3744 | 11.4, 1.15 |

(These replace the rougher times given above, which were read off by eye with different rules.)
- At 0.19 each seed beats its own 0.21 run, by 840, 2450 and 550 tu. Three pairs, all the same way: likely better, not proven.
- **The failure has changed sides.** At 0.21 the neutrons mostly speed up and circle too wide. At 0.19 the first alpha to open has in every case lost circling speed, its circle has shrunk to r 1.15 to 1.28, and its protons drift apart. Meanwhile the other alpha of the same stack keeps its speed (L 14 to 16) or gains some. So no single push suits both alphas of one stack: 0.19 lies at the balance, and they wander off it either way.
- Why the balance is so touchy: speed settles where push = drag, and the inward hold hardly changes with distance, so r goes as v squared and L as v cubed. 10 % in the push is about 30 % in L. Between 0.19 and 0.21 lies the whole range from too tight to too wide.
- The same settings and seed gave different histories on the two PCs (3480 and over 3792). One run is one draw; differences of several hundred tu mean nothing on their own.
- In all six stacks the facing protons stayed touching (2.0 to 2.3) for as long as both alphas were whole. The bond between alphas is not the weak spot, the circling is.

**Conclusion.** More tuning of k will not give a lasting alpha or stack; the push or the hold has to correct itself. Two candidates: (1) a proton spin that is earned instead of fixed by hand (§15.92: intake against output, for which Mathis describes a balance but gives no number). That would set the strength without tuning, but by itself it does not react to how fast the neutrons go, unless the charge a proton takes in carries their whirl back to it; this can be measured first on held bodies, by making the neutrons circle at different set speeds and reading the spin that reaches the protons. (2) An inward hold that grows as the neutrons move out. Nothing in the held maps shows one between r 1.5 and 2.

### 15.96 A proton spin that is earned (2026-12-31)

**Why.** The sprinkler push was a number picked by hand (k 0.21), and §15.95 shows that no single number holds both alphas of a stack. Here the push comes from the proton's own spin, and the spin from what goes in and out.

**What pays for the spin.** Looked up in runs already made (tc110/wind.py, held alphas):
- What the protons throw out sideways costs 7060 to 7150 of spin per tu at k 1, density 8000 (about 640 at k 0.21, density 3400).
- The photons' own spin brings in nothing measurable (0.00 to 0.03). Our photons are so small against the proton that even perfectly sorted ones could not bring more than a few units. The neighbour's whirl gives back 2 % at most.
- So with angular momentum alone the proton would stop, and the sprinkler with it. The supply has to come from the stream itself. Mathis: charge blown through a nucleus turns it like wind turns a fan, "the incoming charge (current) is the cause of the spin" (solidlight.pdf); in a weak field the nucleus spins down (pauli.pdf); the feedback runs up to a maximum and stabilizes (pole.pdf). He gives no number.

**Rule** (`CFM_D_FAN=g`, default 0 = off; harness only, `DsmcEngine::swirl_scale` carries the spin to the shader). Each proton has a spin s (equatorial surface speed in c) that sets its own sprinkler, k = s:

I ds/dt = g R W + T,   I = 2/5 M R^2

W = the axial momentum per tu that the incoming photons bring through its two halves, each half counted toward the body; T = the measured axial torque (what the thrown-out photons take away, and any whirl that comes back in). s stays within 0 to 1. Answer time I / 3070 = about 390 tu for light bodies at density 3400.

**The size comes out by itself.** With g = 1, all of the stream's momentum turned sideways at the rim, the most a fan can do, the held runs give these balance pushes:

| held run | push kept up (mean of the protons) |
|---|---|
| lone alpha, density 8000, neutrons at r 1.0 / 1.5 / 2.0 / 3.0 | 0.216 / 0.210 / 0.214 / 0.214 |
| lone alpha, density 3400 (4 protons, 2 runs) | 0.207 |
| stack d 2.3: outer protons / facing protons | 0.207 / 0.201 |

That is the 0.18 to 0.24 that §15.92 found by hand as the window in which an alpha holds, and it does not depend on the density. Mind what it rests on: g = 1 is an upper limit, not a derived value. A fan that catches the stream evenly over its disc would turn it at 2/3 of the rim on average and keep up 0.14, and 0.16 already let the alpha open. And the photons do not get the matching counter-turn, so angular momentum is not conserved in this rule. In a closed account a spinning body in a field without a whirl of its own cannot keep up a net whirl at all; the rule stands in for a supply that Mathis describes but this field does not carry. Mathis also has the proton's outer spin at c (bottom.pdf), where this one settles at a fifth of that.

**Does it correct itself?** Hardly, by the same table: whether the neutrons circle at 1.0 or 3.0 changes a proton's balance by 1 to 3 %. The sign is the wanted one (neutrons closer in, a little more push), but L goes as the third power of the push, so 3 % is about 10 % in L, while the runs of §15.95 wandered by 25 %.

**Checks (cfm97).** Off: the 131 lines of a short held run are the same as with cfm96. On, with the spin inertia made small (3e3): s goes from 0.3125 to 0.19 to 0.22 within 3 tu and stays there. Second new knob, `CFM_D_DRIVE=v` (held runs): the neutrons are carried round the axis at a set speed; prints their sideways and inward force and the protons' stream and spin torque.

**Set for the night (tc111/q111e.sh, ESTELLE, from 02:00 on 2027-01-01, only once the PC is idle).** Four held alphas with carried neutrons (r 1.5 at 0.0107 and 0.05, then r 1.1 and 1.9 at 0.0107) and three free stacks with the earned spin, seeds 2, 1, 3, starting spin 0.21. Written down beforehand:
- Speed of the neutrons: no effect on the protons' stream or spin torque beyond 2 %, even at 0.05.
- Spin of the protons in the free stacks: about 0.207 outside, 0.200 for the facing ones, steady within 0.01 while the alphas are whole.
- Lives between 1500 and 4500 tu like the fixed pushes of 0.19 to 0.21, so no lasting hold. If two of the three stay whole for 6000 tu, this is wrong and the small correction is enough.

### 15.97 User's notes on the helium page, and two tests from them (2026-12-31)

The user looked at the page of §15.94 and asked about proportions, neutron spin, gaps, the reach of the disc and the electrons' path.

**Too tall: right.** The trace (§15.75) is a flat washer: 1.63 wide, 1.00 tall (r to 0.813, |z| to 0.50), height 0.61 of the width. The contact washer, which the page draws, is that shape stretched to fill the radius 1 ball: 2 wide, 2 tall. The stretch keeps the contact distances at 2 and is our choice, not trace data. Mathis (ionic.pdf) takes protons as roughly spherical and draws disks to show spin and emission.

**No gap: a result of the same stretch.** With proton centres at z +-2 and neutrons at 0 the stretched faces touch. The trace's own faces would be 1.0 radius apart in height. But the model does not hold them there by the field: the field presses inward and the contact stops it at 2.

**Opposite neutrons: from Mathis.** deut.pdf has the two He4 neutrons reversed, one upside down to the other, each carrying one of the two charge directions. Protons alike: oxygen.pdf.

**Small balls for neutrons: a drawing convenience** by his own word (per4.pdf). stack.html gives the neutron a z-spin radius equal to the proton's.

**Reach of the disc, from the map we have (q107_5m, band |z| 1.5-2.5 beside the alpha's protons, lambda 1.5):**

| distance from the axis | density (open field 1) | outward flow (c) | share of photons last sent out by the alpha |
|---|---|---|---|
| 1.0-1.5 | 1.056 | 0.066 | 0.31 |
| 1.5-2.0 | 1.037 | 0.048 | 0.22 |
| 2.0-2.5 | 1.008 | 0.025 | 0.14 |
| 3.0-3.5 | 1.002 | 0.006 | 0.07 |
| 4.0-4.5 | 1.004 | 0.002 | 0.03 |

So the disc fades into the background, with no dense shell: the crowding is 6 % at its edge and gone by about 2.5, the flow falls about 3 times per radius beyond 2. The free path (1.5) is our setting, not a Mathis number, and may set this reach.

**Electrons: the odd path is real in the run and does not match Mathis.** In q106_1 (before opening) they sit on average 1.56 off the axis and 0.77 above the proton's centre, so beside the shoulder and below the drawn upper face at 1.0. (An earlier version said photons see the proton as a ball; they do not, see "What touching means" below.) Mathis has the electron in the pole eddy, about 1.5 electron radii out (per4.pdf). Ours are radius 0.2 against 1/1821 = 0.00055, 364 times too wide and nearly as wide as the channel mouth (0.222). One open problem: our mouth is about 400 true electron radii wide, so a true-size electron could fall straight in, while Mathis's pole lets photons in and electrons not (bohr3.pdf). A rule for that is missing.

**What "touching" means (user question, same evening).** The traces never touch. Three different surfaces are in use:

| | true trace (half-height 0.50, r 0.813) | ball of radius 1 round it |
|---|---|---|
| photons arriving at a proton | hit this | pass through it |
| photons leaving a proton | - | start here, along the exit direction |
| photons at a neutron (deflect rule) | - | taken in at the polar opening here, or batted off it |
| body against body | - | stop here (flat faces, stretched washer) |

- So the contact is a wall we put round each body, because the photon rules need the radius 1 balls not to overlap. In the free helium (q101_2, up to t 7000) proton and neutron centres stay 1.96 to 2.05 apart in height, which leaves the traces about 1.0 apart. There is a contact in 9 % of the steps.
- At that distance charge does NOT hold them apart. It presses each proton inward in every record (78 and 92 on average), and the wall carries the load. The two neutrons do not touch each other (2.69 to 3.17 apart); their circling holds them out.
- Whether charge would stop them closer in cannot be seen now: a proton's own output skips the space between its trace and its ball, just where a cushion would form.
- Mathis, for the alpha: the protons' charge leaves to the side, so they do not repel (nuc2.pdf); charge presses from outside (grav4.pdf); the neutrons are posts that work "by mechanical means" (stack.html). No passage found that says a charge cushion keeps alpha nucleons apart; none that rules it out.
- **Test that would settle it (not built):** let output start at the trace, give neutrons the trace's shape for photons, put the contact at the trace too (touching at 1.0). Then hold the alpha at heights from 2.0 down to 1.0. A push that turns outward somewhere = a gap held by charge. The q111 gap runs only look farther out than 2.

**Tests (ESTELLE, reference/tc111/q111e.sh; the three free stacks of §15.96 moved to ISABELLE, scripts/isabelle/queue111):**
- q111_m1-m3: one held proton and its flow map at free path 1.5, 0.75 and 3. Expected: no dense shell at any; the reach grows with the free path. If it does not grow, the reach is the proton's own.
- q111_g1-g3: held alpha with the protons at z 2.15, 2.3, 2.6 (q111_h1 is the touching one, 2.0). A field-held gap would show as a push apart that turns into a pull together farther out. Expected: a pull together at every distance, so no such gap.
- q111_s1, s2: free lone alphas with the earned spin, seeds 2 and 3, to compare with the stacks.
- Each new kind ran 60 steps without errors; those numbers are noise.

### 15.98 Real spin shapes: no wall at radius 1; what size an electron should be (2027-01-01)

**User:** build the real shapes, but ideally the bodies are "free to move as close or far as the forces allow and the inward and outward photons mixing at every distance". And the true-size electron looks like the old resolution problem: how to do better without days of running?

**First, the gap runs of §15.97 (q111, walls on, held, seed 1).** Inward push on a proton (mean of the two): 42 at height 2.0, 30 at 2.15, 22 at 2.3, 3 at 2.6. It fades and never turns outward, so there is no gap held by charge outside the wall.

**Reach of a lone proton's disc (q111_m1-m3).** Outflow on the equator at 2.25: 0.035, 0.040, 0.038 and at 3.05: 0.014, 0.018, 0.017 (density x c) for free paths 1.5, 0.75, 3. A factor 4 in the free path does nothing visible, so the reach is the proton's own (the second branch of the §15.97 prediction).

**Free lone alphas with the earned spin (q111_s1, s2, walls on).** Seed 2 stays closed for all 6000 tu (3336 with the fixed 0.21). Seed 3 is closed at 6000 too (1896 with the fixed 0.21), but not throughout: from 1776 to 2760 its protons stood wider than 4.1 (at most 4.36), then it closed again by itself and stayed closed. The earned spin sits at 0.204-0.207. Not permanent by itself: in seed 2 the neutrons' circling still fades (radius 1.46 to 1.25, angular momentum 15.8 to 12.1, in 1e-3) and the pairs slide together by 0.47 at the end. In seed 3 it fades less (1.46 to 1.30, 15.7 to 13.6).

**Circling checks (q111_h1-h4, held, protons at 2.0).** At the free speed 0.0107 the field neither drives nor brakes the neutrons (sideways -6 to +8 at radius 1.1, 1.5, 1.9); at 0.05 it brakes them with 131. The inward pull on a neutron is about 240 at 1.1 and 1.5, and 188 at 1.9. The protons are pressed in by 21 at neutron radius 1.1 and about 40 at 1.5 and 1.9: neutrons close to the axis weaken the press.

**The real skin (cfm98, off by default).** `CFM_D_SKIN=trace` + `CFM_D_SHAPE=real`:
- What a proton or neutron sends out starts at the edge of the trace itself (reach 0.813 across, 0.5 along the axis, edges rounded by the ball radius 0.125), along the same exit direction as before.
- A neutron takes in and bats off photons at that same skin; its opening stays 0.465 wide, on the flat faces. Its skin turns with surface speed c x the outer spin at the rim.
- A proton still takes photons in at the swept ball, as before. The pole lane starts at the skin's mouth, and its aim points move to the skin's height.
- Bodies touch only where the traces would: 1.0 apart stacked (was 2), 1.626 side by side (was 2). An electron meets the washer, hole and all, so it can sit in the hole.
- The fan's lever arm (§15.96) becomes 0.813. Spin inertia and the gyro part are left alone.
So the space between trace and radius 1 now has incoming and outgoing photons colliding in it like anywhere else. What is left of the contact is solid against solid. Limits: the skin closes the hole's mouth for outgoing photons and the neutron (a flat face), and cells are 0.25, so a gap below about 0.25 is resolved only in flight, not in collisions.

Checks: `real_skin_fills_the_gap_and_balances` (traces 0.2 apart: momentum balances to 0.08 of 341, nothing inside the neutron, 162 outgoing photons beside the proton against at least 132 expected, 31 with the ball) and `real_trace_touches_only_where_the_traces_do`. A trial showed held bodies still went through the old ball contact and were moved (1.10 became 1.19); fixed before any real run.

**Running: q112 (ESTELLE, `reference/tc112/q112e.sh`), the alpha held closer and closer,** seed 1, neutrons at r 1.5: z 2.0 (compare 42 with the wall), 1.7, 1.5, 1.3 (with a flow map), 1.1; neutrons closer in: r 1.25, 1.0, 0.85 at z 1.1, r 1.0 at z 1.3. If charge holds a gap, the push on the protons turns outward somewhere between 2.0 and 1.1. My guess is that it stays inward: a proton's own output is only about 9 % of the photons right beside it in the gate. An outward push at any z would prove me wrong and set the gap.

**Electron size.** Finer resolution is not what is missing. The engine already hits a ball of any size exactly (the cells matter only for photon-photon collisions). Brute force fails on counting: at 1/1821 of the proton's radius an electron meets one of our photons every 310 tu, so the force needs 130 000 times as many photons for what r 0.2 has now. But such an electron does not change the flow either, so it can be followed afterwards through a measured flow map, in seconds (`reference/tc112/tracer.py`, `stream.py`).

Mathis gives the electron three sizes, and our 0.2 is none of them:
| what | size (proton = 1) | source |
|---|---|---|
| body | 0.00055 | 1/1821 |
| charge it takes in | 0.0132 (ours, from 1/1822 of our proton's 3373 photons per tu) | "determined by its mass" (charge3.html); 1/1822 (fermi.pdf) |
| charge it can block at a pole | 0.133 (ours, 0.6 x our mouth 0.222) | up to 658/1821 = 36 %, by its fast spin (per4.pdf) |

With the bare body, the electron would be pushed 1821 times less per mass than a proton, because push goes with area. With the intake set by mass, both respond alike.

**A small electron has nowhere to rest.** In a steady flow as much charge goes into any empty region as comes out (measured: net within 0.04 through cylinders 1.5 to 3 around the lone proton, against 0.3-0.5 through the sides). A ball too small to change the flow is pushed along it, and a flow with no sink cannot press it back from all sides at once. Tracer, lone proton q111_m1, 25 starts at rest, catch radius 0.0132 and 0.0234 alike: 20 end on the trace, 5 are carried off, none stays at the pole. Not modelled there: the trace batting the electron back, the electron's own output, circling starts. So whatever holds the pole electron has to come from what the electron itself does to the stream, which is what per4.pdf describes (a "little charge blender").

**Then: q112f (`reference/tc112/q112f.sh`, cfm99),** a free electron let go 0.2 above the mouth of a real-shaped proton (1.5 electron radii, per4.pdf), mass 1/1821: size 0.133 sending its intake out as a disc (30 deg, as in §15.32; seeds 1, 2), 0.133 just batting photons, and 0.0132. Expected from the tracer: the small one falls in. The 0.133 ones are the real question.

## 12. Out of scope for this step

Moving or rotating bodies (atom-mode coupling), the Godot live view, >44M photons,
spatially varying `photon_fraction`, electron bodies in stacks.
