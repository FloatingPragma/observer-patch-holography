# What does the observer weigh when the route changes?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

On both Level 13 guides, changing one side contact reversed the independent recoil reading. The same retained-partner tag passed at the receiver in every resolved recoil bin. Before localization, the energy excess over a matched colour-only run stayed at about 17 exchange units. Conditioning on the receiver's local click changed that energy comparison. Local loop interferometry read a trivial phase on all three routes and resolved the inserted phase in its positive control. These are distinct observer records. They do not identify bulk velocity, transported winding, or a particle rest mass. [Joined receipts](matched-tag-observables.json) · [Replay](matched_tag_observables.py)

The [independent recoil follow-up](IMPULSE_SHELL_BENCH.md) measures launch and stop impulses on sharp guide lines, compares their energy with the same type of colour-only reference and holds out both impulse settings and an entire circuit. It separately checks that the moving, colliding packet is not such a sharp line.

## Matched launches and receiver records

Use the registered 18- and 30-port Level 13 circuits from the [bound-pair and recoil comparison](BOUND_PAIR_COLLISION.md). This is a simpler target than that moving two-stock pair. A single mobile weak stock has a supplied singlet tag with an isolated, retained partner. A distinct colour stock serves as a reference on the circuit. The two weak alternatives give the same orbital evolution under the occupied–vacant contrast and literal swap, since both have sharp load one and both differ from the colour label. The isolation, tag, reference stock and detectors are commissioned controls. The archive verifies the wiring, not these new acquisitions.

Keep the source packet, its phase gradient, the reference preparation and the receiver fixed. Park the side seam, restore it, then additionally park one ring contact on the short route. The third arm still has a connected detour. All changes precede launch. For the 18-port circuit the local target is station 1014060 port 10, and for the 30-port circuit it is station 1014252 port 0. Read terminal localization and colour modes jointly at clock exposures 11 and 20, or 17 and 32. The clock is an exchange-duration calibration. The location detector records a material port, not a bulk location.

At the later exposure, the tag read is a joint parity comparison with the retained partner after a local hit. It distinguishes the singlet from the phase-reversed pair (pass probability 0) and the mode-matched local replacement with the same weak marginal (pass probability 1/2). The controlled alternatives use the same orbital count table and different calibrated parity outcomes. This tests an internal correlation across the system. It does not distinguish a perfect recreation of the complete joint preparation.

| Outer contact menu | Receiver hit probability, 18 / 30 ports | Reference recoil, 18 / 30 ports |
|---|---:|---:|
| Cycle, side parked | 3.6435% / 1.5203% | +0.2551 / +0.2925 |
| Same cycle, side open | 4.5202% / 2.5747% | −0.2824 / −0.2210 |
| Side open, ring contact parked for detour | 21 / 1,620 hits | +0.0172 / −0.0033 |

Hit counts and mode readings use 8,388,608 starts per bank and retain every miss or off-guide outcome. The recoil statistic is the change in the colour detector's mean signed sine of its cyclic mode, minus the change on the same contact menu with only the colour stock. Off-ring colour is counted with a separate label and contributes zero to this particular statistic. Its simultaneous half-width is 0.00757. The 30-port detour result is compatible with zero. On the shorter detour trials the receiver records zero and two hits respectively. The rare-hit arms support much less conditional precision than the main route arms. [Joint mode, tag and short-clock counts](matched-tag-observables.json)

## What the loop assay does and does not observe

At the source and after a matched local capture, use the received stock as an interferometric probe of actual internal cell triangles. Compare an enclosing loop, its two-face enlargement, a bypass and a reversed loop. The other vertices are empty under the guide preparation and the unused links are parked during the read. At each isolated link the one-stock dwell is $\pi$ in exchange units. The real exchange transfers the stock with unit amplitude, with the common idle phase removed. Both quadratures are read on separate matched acquisitions. A declared clockwise $\pi/2$ phase inserted in the meter gives the same signal on the enclosing and enlarged paths, zero phase on the bypass, and the opposite phase on reversal. Without the inserted control all four loops read the trivial class both before and after flight.

This measures the *specific port-loop phase* of the declared stock-and-vacancy instrument. It does not read all seam histories or simulate an evolving link-flux register. The original partner parity can therefore persist while this phase reader sees no nontrivial winding. The inserted phase is a positive assay control, not discovered transport. Earlier contour and interferometer scope (recorded LDC path `science/RELEASED_WINDING.md`)

## What an observer weighs

Independently prepare the same colour launch without the weak stock, with the exact same contact menu. The phase meter compares each preparation with the idle apparatus. The reported excess subtracts the measured colour-only energy. The parked partner is treated the same way in both branches. Thus the comparison includes interaction of the weak stock with the reference and contacts. It is not the energy of a bare, isolated weak stock.

Three distinct banks weigh the initial release, the terminal release without a location query, and the preparation conditioned on the receiver's click. All phase readings use the same exchange exposures and an independent idle arm. A separate bond meter gives $8P(\text{unequal load})+P(\text{odd exchange})$ summed over the declared links. It agrees with the corresponding phase intervals. The receiver-conditioned phase and bond banks sample the specified conditional state on fresh copies. They are not extra observations extracted from the handful of original detour clicks.

| Contact menu | Unfiltered terminal excess relative to colour only, 18 / 30 ports | Excess after a receiver click, 18 / 30 ports |
|---|---:|---:|
| Side parked | 17.02 / 16.99 | 17.48 / 17.64 |
| Side open | 17.02 / 17.00 | 17.64 / 17.58 |
| Detour | 16.98 / 17.02 | 16.54 / 17.34 |

All entries use exchange-energy units. Each difference carries a conservative interval derived from the two phase banks, with half-width about 0.145. The initial and unfiltered terminal readings agree on each unchanged Hamiltonian. The conditional and unfiltered terminal energies describe two different record ensembles. Their difference is not by itself a measurement of the detector's work. In particular, forcing a location read and then dividing the new energy by $c^2$ would not weigh the freely propagating excitation in its rest frame.

### Check the entropy bridge against a second energy meter

Within the same two-stock sector, independently prepare a declared Gibbs reference. Calibrate its inverse temperature from the occupation odds of two levels after accounting for multiplicity, using the separately specified gap between them. Then measure both reference and signal histograms in the energy-line reader. Resolve levels, not a preferred basis within a degenerate line. The entropy term uses the distribution lifted uniformly within each line, including its multiplicity. No claim of complete tomography or a native Gibbs reference is made.

In each of the six arms, $(\Delta S+D)/\beta$ for the receiver-conditioned preparation agrees within **0.05 exchange units** with a separate phase comparison against that Gibbs reference. For example, the 18-port side-open arm gives **5.696** from counts and **5.692** from phase, as differences from the thermal reference. This is not the colour-only energy subtraction in the table above. Temperature, reference, and measured system have to be specified before an entropy ledger can be read as energy. [Finite Gibbs identification](../../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean)

An independent identifiability control adds $2N_{\rm weak}$ to the generator, leaving the comparison with no mobile weak stock unchanged. All position, recoil, retained-tag and fixed-sector Gibbs probabilities stay the same. In that sector the effect of the offset on free evolution is only a common phase and the Gibbs normalization cancels the added constant. A cross-sector idle phase comparison measures the offset anyway, resolving about **+2 exchange units** in every arm. Measuring more position, recoil or fixed-sector entropy samples would never fix that reference. A physical rest mass needs an independently established energy comparison and a common calibrated mechanical recoil relation on the same propagating excitation. Neither a mode label nor the entropy of its record is that invariant by itself.

Replay from RER:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.matched_tag_observables --verify
~~~
