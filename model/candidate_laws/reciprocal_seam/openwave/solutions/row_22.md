# Row 22 · Strong force: confinement

Two colour changes at adjacent sites cost one exchange unit in the symmetric ordering and two in the antisymmetric ordering. At separations of two, three and four ring steps, both preparations cost two units. Every site had the same electric charge in both settings. [How does the work to separate two colour changes depend on distance?](../row_13/colour_trimer/README.md)

On the enrolled path 2–5–7, two contacts acting together return the middle stock to its original state while the endpoints undergo a coherent partial exchange. The probability of exchanging two different endpoint colours is three quarters. [Can two separated colour stocks interact through a neighbour?](../row_22/endpoint_exchange/README.md)

Observers 2, 5 and 7 prepared one colour singlet on three occupied sites. Observer 2 turned its stock, and 7 measured its own stock after two controlled exchanges. Its readings separated eight colour directions while every site kept the same electric charge. Reversing two source commands gave a predicted difference of 0.36416 in detector probability. The independent simulated counts gave 0.36087. [Can one receiver distinguish all eight colour directions?](../row_12/colour_transmission/README.md)

**Well-posed on observer records.** Official requirement ([OW-22](../../../../evaluation/openwave_criteria.json)):
"Measure a linear confining potential between identified colour charges and recover a string tension near 1 GeV/fm."
[All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1` (Level 202 manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`). Row record: [row 22](../row_22/README.md).

## The observation

Three records make physicists assume a linear potential. Heavy-quarkonium spectroscopy: the charmonium and bottomonium
lines (photon and dipion transition spectra) fit the Cornell form V(r) = −(4/3)α_s/r + σr, and the 2S−1S spacings of
the two systems are nearly equal although the constituent masses differ by a factor of about three. Regge trajectories:
resonance spin J against squared mass M² is linear with slope α′ near 0.9 GeV⁻², which a rotating string reads as
σ = 1/(2πα′), about 0.18 GeV² or 0.9 GeV/fm. No isolated quark is ever recorded ([row 12](row_12.md)), and
high-energy jets end in showers of hadrons. Lattice computations of Wilson loops reproduce the same σ.

In an OPH universe the requirement is a relation among readings of named observers. Observers A and B hold the two
colour endpoints, identified by the row 12 readers (charge class, colour centre, Casimir). They measure their separation
R with their own ruler: a two-way signal time on A's calibrated clock, cross-checked by a surveyed bearing or area.
They record the work W they pay to change R, summed from local seam payments against a vacuum reference, on A's clock.
The requirement: W(R) grows as σR at three separations, a fourth separation held out; the slope differs between the
colour-singlet and non-singlet sectors at equal electric charge; and σ converted with independent length and energy
anchors lies near 1 GeV/fm.

## The chain

1. **declared** Seam cost of a colour link. The code average of a plaquette cost is 1 − Re tr₅U_P/5
   ([gauge paper L1320-1324](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1320));
   restricted to a colour holonomy W it is (3/5)(1 − Re tr W/3), the Wilson plaquette action with β = 6/g²
   ([gauge paper L1356-1358](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1356);
   [flagship L2379-2383](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2379)). The colour
   centre is the flux classes 2 and 4 of
   [`thm:defect-classes`, L2262-2275](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2262).
   Stated in the papers; no Lean module.
2. **open (first open link)** Colour links that act on the code. The gauge paper states: "native colour holonomy is
   trivial ... No operation of the law gives the code a phase from either link quantity"
   ([L1259-1270](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1259)).
   A colour-singlet receiver returns tr W/3 = 1 under native operations in both orders and 1/9 with a supplied
   noncommuting link, and "A gluon reading on the law needs an operation outside full-stock permutations"
   ([L1374-1380](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1374)).
   The [exact test of this premise](../premises/fractional_endpoints/README.md) proves (`run_class`) that every
   registered seam comparison writes the same flux record in every colour sector. Register PR-54 (Partial), PR-35
   (Open).
3. **standard** Area law. For the Wilson action at strong coupling the loop expectation falls as exp(−σ·Area) (Wilson
   1974; proved at strong coupling by Osterwalder and Seiler 1978); for SU(3) pure gauge, lattice Monte Carlo shows no
   zero-temperature deconfining transition at any β. The static energy V(R) = −lim_T (1/T) ln⟨W(R×T)⟩ then grows as σR.
   OPH premises before it applies on the law: link 2; a positive transfer matrix along a named observer's clock
   (reflection positivity); the observers' chart with three directions (`thm:rank-three` holds on one cell; the chart
   from the law's own records is a required extension,
   [flagship L3107-3110](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3107)).
4. **standard** Phase check of this action: first-order deconfinement at β_c = 5.6925(2) for N_t = 4 with
   T_c/√σ = 0.598(3)
   ([gauge paper L1361-1363](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1361),
   Boyd et al. 1996).
5. **declared** Coupling at the cell: equal bare couplings g₃ = g₂ = g₁ in the grand-unified normalization
   ([flagship L2372-2376](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2372)); the declared
   chain gives α_s(m_Z) = 0.11834 against the measured 0.1180(9), and "the chain is not derived"
   ([gauge paper L1333-1354](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1333)).
   Register PR-37 (Open).
6. **standard** Dimensional transmutation: with asymptotic freedom ([row 23](row_23.md), link 3) σ is a fixed multiple
   of the square of the scale at which the running coupling becomes strong; a lattice computation gives the multiple.
7. **open** Units and ruler: a length anchor (PR-17 Open; map M1) and a clock and energy anchor (PR-15 Open; map M2,
   [flagship L3240-3245](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3240)), and a
   separation from the endpoint observers' own records (PR-160 Partial). Journal hops are no ruler: at eight hops from
   donor 48006004 the relaxed electric cost reads [3.679512, 3.784086] at row 48006123 and [2.187728, 2.230821] at row
   48006722, the effective resistance of the enrolled wiring ([relaxed potential](../row_22/RELAXED_POTENTIAL.md)).

With links 2 and 7 discharged and the further premises of link 3 met, links 3 to 6 give A and B a work linear in their
measured separation with a colour-specific slope, and a tension in GeV/fm from the declared coupling chain of link 5.

## The premises

- PR-54 (Partial) in the [register](../../../../../docs/registers/OBSERVABLES.json): one gauge connection, currents,
  field strength and local action. Here: colour holonomies on seams acting on the code. The
  [exact test of this premise](../premises/fractional_endpoints/README.md) gives the same electric work in every colour
  sector at every separation, from a reader that sees only charge; the material meter separates pair sectors by 1 at
  contact and by 0 at separations 2 to 8 at pinned positions. A colour link of energy C₂/2 per seam would add −d
  between the antisymmetric and symmetric sectors; neither registered reader includes such a term, so this value is
  computed, not read. A reader-level planted-link control is not yet shown.
- PR-35 (Open): the realized loop classes generate the ℤ₆ kernel (same-source loop-to-kernel identity).
- Diagnostics of the computation, no link of the chain: 28 booked one-contact colour transfers on the radius-24 chart
  give field-budget infima of 1/2 (eight) and below 1/2 (twenty, 0.339736 to 0.5) under commissioned bookings and
  forward face updates ([booking infima](../row_22/booking-infima.json)); on the 92-seam chamber
  0 ≤ H₁⊗I − H₈ ≤ (3/2)I over 552 configurations, with equal accessible spectra beyond contact when the boundary is
  closed ([colour channel, L23-27](../row_22/COLOUR_CHANNEL.md)); contact contrast 3/4 (0.766 ± 0.057), exactly
  zero at two to seven contacts ([colour string tests](../row_12/colour_string_tests/README.md)).
- PR-15, PR-17 (Open, calibration): anchors from other rows; a tension in GeV/fm counts as a prediction only if both
  anchors are fixed without this row.
- Identified endpoints: [row 12](row_12.md), links 4 and 9.

## The experiment

**E22, link 2, in three steps.** (a) Structural: prove on every finite enrolled graph with one fixed antisymmetric
source pair, one mobile colour, matched charges, native current writes and face steps that the sector-difference
operator of the material meter is supported on contact configurations with norm at most 3/2 (the chamber proof of
[COLOUR_CHANNEL.md](../row_22/COLOUR_CHANNEL.md) in general form). Exhaustive check on the 92-seam chamber and on two
chambers cut from the complete Level 2 sphere (manifest SHA-256
`1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`). Falsifier: a nonzero sector difference at two or
more contacts. (b) Reader-level control that can fail: write a supplied noncommuting colour link (the gauge paper's 1/9
control) into the program on every seam of a two-cell-wide strip, so that booked exchanges carry the code through it;
the colour-singlet receiver and the material meter must read a sector difference that grows with the number of
enclosed plaquettes. If they read no growth, the readers are blind and step (a) says nothing about confinement. (c) On a
declared construction with colour links acting on the code: matched singlet and octet preparations on a complete small
sphere at three separations, ranged by two-way signal time on the port-zero clock (gap (5 − √5)/2), work as summed local
payments against a vacuum reference, a fourth separation held out. Observers: the two endpoint owners and the seam
owners of each booked path. Where and size: [row 22](../row_22/README.md) (extend
[colour_channel.py](../row_22/colour_channel.py), a new Lean file) and the
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider); (a) and (b) one owner, days. Serves rows
12 (link 10), 13 (colour-specific binding), 18 (bound pair against breakup) and 23 (the planted link gives a coupling at
two scales).

**Ranging and the electric control of step (c).** On the complete small spheres the light of the [declared
construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) travels at c·tick = h√(3/2)Δ in
every direction of a regular patch of face spacing Δ, and observer 0's signed pulses change the readings of the
receiving owners by the predicted amount in 48 paired tests
([evidence entry E20](https://ldc.floatingpragma.ai/evidence.html#E20)). The ranging that step (c) needs is the
experiment that reads range and bearing with this light, with a stable angle estimator on the complete sphere. The
quantized electric field of the same construction is the colour-blind control. Two static strict pairs couple through
the cross term (Dd_A)ᵀ(DDᵀ)⁺(Dd_B) of the closed graph
([pair field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field)),
and in the comparison with a flat continuum in two directions the static potential of a charge is logarithmic in the
separation, so there the work that separates two opposite charges grows logarithmically. A work-against-separation
reading must exclude logarithmic growth before it supports a linear colour slope.

## The challenge

A reading of the row takes two of its words, "potential" and "between", as a function of a coordinate distance
between two static things in a space. OPH reads the requirement as the work two endpoint observers record against a
separation they measure with their own ruler; a count of record transfers is no ruler, and on this law equal hop
counts give unequal electric costs. Ordinary QCD agrees on the operational point: the linear potential is defined for
static colour sources through Wilson loops, and with light quarks the string breaks once creating a pair is cheaper, so
"linear" holds for a stated preparation and range.

## Answer to OpenWave

The row asks for a work that grows linearly with the distance between identified colour charges, with a tension near
1 GeV/fm. In an OPH universe the work is what two observers holding the endpoints record against a separation measured
by their own clock and ruler. The papers fix the link cost at the cell as the Wilson plaquette action, and the area law
of that action (standard lattice gauge theory) gives the linear growth once colour links act on the code, a positive
transfer matrix runs along a named observer's clock and the chart with three directions comes from the law's own
records. On Reciprocal Seam the electric work of booked transfers is colour-blind and path-dependent, and the
commissioned material meter tells colour sectors apart only at contact, by at most 3/2 meter units. Not yet shown:
colour links acting on the code (PR-54), a reader-level planted-link control, the transfer matrix and the chart from
the law's own records, and the length and energy anchors (PR-17, PR-15).
