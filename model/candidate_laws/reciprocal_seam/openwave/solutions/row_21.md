# Row 21 · Lorentz covariance

**Well-posed on observer records.** Official requirement ([OW-21](../../../../evaluation/openwave_criteria.json)):
"Establish Lorentz covariance without a preferred inertial frame, including contraction of boosted states and an
operational signal-speed bound." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`, run manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. Row record: [row 21](../row_21/README.md).
Simulator: [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider).

## The observation

A Michelson interferometer shows no fringe shift when it is turned or when the laboratory changes its velocity
(Michelson and Morley 1887, Kennedy and Thorndike 1932): the two-way speed of light is one number in every bearing and
state of motion. Fast ions show the second-order Doppler shift √(1 − v²/c²) (Ives and Stilwell 1938). No signal has been
timed faster than light over a surveyed baseline. Contraction follows from these readings, and the field of a fast
charge arrives flattened along its motion.

In an OPH universe these are comparisons of named observers. A rest family {A, B}: A's round trips to B stay constant on
A's cell clock. A moving family {A′, B′}: a released body with a clock of its own. A signals, B replies after a
turnaround d on B's clock, and A reads the two-way speed 2L/(τ₂ − τ₁ − d) over a separately surveyed baseline L. The
row: (a) over all channels that speed has one largest value, for every pair at rest and for both families; (b) ticks of
A reach A′ at period kT and ticks of A′ reach A at the same kT, so no record singles out a state of rest; (c) A reads
both ends of the moving body at events its radar rule calls simultaneous and finds L₀√(1 − v²/c²), L₀ the comoving
reading; (d) receivers at rest read the seam record of a passing charge, and one rule gives that record in both
families.

## The chain

1. **One public history.** `thm:confluence` ([flagship
   L976-982](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L976), journals
   [L1017-1033](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1017)), `prop:rs-journal`
   ([spacetime paper
   L762-772](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L762));
   Lean [`newman_unique_nf`](../../../../../Lean/ObserverPatchHolography/AbstractRewriting.lean#L97). Consumes journals
   with protected readings, a descending count and commuting appends. Gives each observer one complete journal under
   every maximal accepted schedule. **proved**; **measured**: eight dispatch orders, one set of journals ([flagship
   L1035-1037](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1035)).
2. **An agreed order.** `thm:source-causal-precursor` ([flagship
   L1539-1566](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1539)); Lean
   [`finiteLog_has_separated_forwardCausalPlacement`](../../../../../Lean/Geometry/SourceDerivedSpacetimeCarrier.lean#L500).
   Consumes commits citing supplier, gateway and version. Gives a finite causal set with heights, placed in a carrier
   with one time and three space directions; the height "is no operational clock" ([flagship
   L1583-1584](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1583)). **proved**.
3. **A record is a cap; no delivery crosses more than one gateway per version.** Lean
   [`holds_iff_graph_ball`](../../../../../Lean/Geometry/ObserverReceiptShells.lean#L59): the record of observer p at
   its version u holds exactly the origins within u enrolled gateways of p. **proved**. A version counts p's own
   records: "the records fix no duration per journal version" ([flagship
   L1437-1440](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1437); Lean
   [`Time.ClockComparison`](../../../../../Lean/Time/ClockComparison.lean)).
4. **Caps and the Lorentz group (mathematics).** The record of p at version u is read into that of q at version v
   exactly when v − u is at least their separation ([consensus
   reader](https://github.com/muellerberndt/large-defect-collider/blob/main/ENGINE.md#consensus-on-a-complete-sphere));
   by the triangle inequality the first cap then lies inside the second. On a round sphere the cap of centre n and angle
   θ is the unit spacelike vector (−cot θ, n/sin θ) of a Minkowski space with one time and three space directions, a
   point of a one-sheeted hyperboloid. One proper cap contains another exactly when the difference of their vectors is
   future causal. The conformal maps of the sphere act as the Lorentz group and keep containment (flagship `eq:lorentz`,
   [L1518-1525](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1518); Lean
   [`OrientedLorentzEquiv.celestialAction_trans`](../../../../../Lean/Geometry/CelestialSoldering.lean#L63)). The same
   space holds hyperbolic three-space, whose boundary at infinity is the sphere
   ([`Geometry.ObserverFrameHyperboloid`](../../../../../Lean/Geometry/ObserverFrameHyperboloid.lean)). **standard**
   (Ratcliffe, Foundations of Hyperbolic Manifolds); the cap statement has no Lean module. The hyperboloid has two
   directions of space and one of time.
5. **What the consensus reader measured.** Its sphere chart is this hyperboloid, with cap angle π(v+½)/(D+1) at version
   v, greatest separation D, nothing fitted. It keeps 90.1, 92.5, 96.5 and 97.2 percent of the agreed pairs on Levels 1
   to 4. Its Lorentz transformations order every pair as the chart does (978 Level 1 records). Each observer has its own
   flat chart, with two space directions, in which it rests at the centre ([consensus
   reader](https://github.com/muellerberndt/large-defect-collider/blob/main/ENGINE.md#consensus-on-a-complete-sphere)).
   **measured**. A chart time is no clock, a chart distance is no range, the number of chart directions is no measured
   dimension, a chart point is no observer, and the agreement follows from the journal rule.
6. **Two rulers from the agreed order.** The exact test of this premise ([clock and
   ruler](../premises/clock_and_ruler/README.md)) reads, on complete spheres of Levels 6 to 8, the first-receipt range
   (half a round trip on an observer's own count) and the chain range of read chains for the pairs of stations on one
   large face of the screen. **measured**. An observer with its own row holds two ranges to each station and no bearing.
   With every gateway enrolled the chain ruler fits a flat chart with two directions to 0.10 to 0.21 percent, and the
   front of first receipts has six sides along the gateway directions of the screen, with the closed-form amplitudes
   2/35 and 2/143 of counting gateways on a lattice of triangles. The chain range belongs to its chain length and is a
   range only for chains long against the separation. On the registered spheres both rulers miss a flat chart by 2 to 6
   percent on average, the mean misfit alone does not tell a corner of the screen from a large face on Levels 6 and 7,
   and the chain range is no distance for a share of the pairs. The six sides are a property of the wiring that stores
   the records. A first receipt is a journal delivery: the reader identifies no signal and reads no limiting speed.
   Neither ruler has a unit of time.
7. **One limiting speed in every bearing on an observer's clock: open (first open link).**
   `thm:operational-cone-selection` ([spacetime paper, fragment
   L37-49](../../../../../paper/tex_fragments/OPERATIONAL_CAUSAL_SELECTION.tex#L37); [flagship
   L1648-1651](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1648)), **proved**: a closed
   convex pointed cone of possible influence that is kept by a finite irreducible rotation group, such as the sixty
   carrier rotations of `thm:rank-three` ([flagship
   L1262-1274](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1262); Lean
   [`Screen.PortGramRepairBand`](../../../../../Lean/Screen/PortGramRepairBand.lean)), and by boosts along one axis is
   the cone t ≥ ‖x‖ on an additive clock. It consumes boosts that act on histories, interventions and readouts: "an
   algebraic action on the celestial sphere does not establish it" ([spacetime paper
   L1596-1598](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1596)).
   Links 4 and 5 give the algebraic action on a chart, and link 6 reads no signal. To prove: one identified signal of
   the law whose two-way time on a cell clock is one function of range for every pair of stations and is the shortest of
   all channels, kept when the rest family is exchanged for a moving one; and a reading of the third space direction, of
   which the hyperboloid of records has two. [Register](../../../../../docs/registers/OBSERVABLES.json): PR-160
   (Partial); PR-53, PR-74, PR-164 (Open).
8. **A boost from two free wave trains.** Two free trains of the seam field on a periodic planar screen give a clock and
   a ruler whose transition converges to a Lorentz boost, with error falling as N⁻². At period 512 the held waveform at
   seven receivers is met within 0.01606, against 0.89754 for a common time ([optical boost
   record](../row_21/signal_order/PHASE_FRAME.md#held-signals)). The recurrence is the variation of a planar action
   whose refinement limit a boost preserves, the action of the source-free amplitude in two directions ([same
   record](../row_21/signal_order/PHASE_FRAME.md#which-symmetry-follows)). **measured**; **declared**: the face update
   ([specification](../../SPEC.md#electric-seams)), the periodic repetition, field phases as clocks. On that screen a
   sharp front runs √6 times faster than the long waves, and directed neutral tags reach squared speeds 3/4 and 9/16
   against the wave's 1/2 on the one-exchange calendar ([row 29
   record](../row_29/README.md#is-the-wave-speed-the-limiting-signal-speed)).
9. **A body that moves: open.** Twelve null tests certify a transition between two charts as Lorentz up to scale,
   LᵀGL = λG ([spacetime paper
   L1670-1691](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1670),
   **proved**; transition object in Lean
   [`Geometry.LorentzOverlapCocycle`](../../../../../Lean/Geometry/LorentzOverlapCocycle.lean)), once records of a rest
   and a moving family supply it; the contracted reading L₀√(1−v²/c²) of identified endpoint records is then
   **standard** (Rindler, Introduction to Special Relativity). The exact test of this premise ([free
   body](../premises/free_body/README.md)): no native operation moves a settled single on the complete Level 1 and Level
   2 spheres (164 contacts and 22 abstentions; 671 and 118; Lean
   [`services_keep_single`](../premises/free_body/FreeBodyCensus.lean)). A clock carried by booked exchanges reads its
   active exposure, 1.042969 to 1.051546 at reunion against 31.812528 to 31.842070 for uniform radar legs ([reunion
   record](../row_21/signal_order/CLOCK_SIGNAL.md#clock-departure-and-reunion)). **measured**. PR-156 (Open), PR-157
   (Partial).
10. **Charge and field under one law: open.** Matter writes the seam field: under three incoming fluxes 932 ordinary
    services per arm leave the charge at its source, and a booked exchange moves one unit and shifts the seam by it
    ([row 21 record](../row_21/README.md#compare-the-same-charge-across-opposite-field-preparations)). **measured**. The
    exact test of this premise ([seam field on matter](../premises/seam_field_on_matter/README.md)): on one cell and on
    the smallest enrolled closed route of the complete Level 1 sphere, a sharp seam or face value changes no record of a
    transported charge under the registered exchanges and repairs and a face step whose word phase is affine in the
    values; the same reader resolves a planted loop phase of 2⁻²⁰ of a turn. The registered face step updates sharp
    numbers, and the specification fixes no phase for a superposed field word. A value-dependent phase, which a force
    needs: not yet shown. PR-161 (Open). With links 7, 9 and 10 discharged, the cone theorem and the null tests give A
    and A′ one limiting speed, the reciprocal Doppler factor and the contracted reading.

## The premises

- PR-160 (Partial): the cell clock beats at (5 − √5)/2 per booked exposure on Levels 10, 13 and 202 ([flagship
  L1408-1420](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1408), measured). A duration per
  journal version: not yet shown.
- PR-53 (Open), one null signal: the long waves of the declared field have limiting group speed squared 1/2 in the
  neutral range, directed tags reach 3/4 and 9/16, and in the neutral one-stock sector the chance of an arrival decays
  outside a cone of half an owner hop per exchange exposure ([signal cone
  record](../row_21/signal_order/SIGNAL_CONE.md)). A cone shared by all channels: not yet shown. The front of journal
  deliveries is no reading of a signal speed.
- PR-52 (Partial), PR-16, PR-164 (Open): the consensus reader supplies a chart of the agreed order. Ranges and clock
  readings on the same events: not yet shown.
- PR-74, PR-156 (Open), PR-157 (Partial): the free-body test stops one mechanism, translation of a settled single by
  native operations. Its untested alternative is a load difference that travels through ordinary contacts before
  settlement.
- PR-119 (Open): `thm:conditional-cap-modular` ([spacetime paper
  L1804-1818](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1804)),
  the papers' route from caps to boosts as flows of records; no record of it on this law. Register row
  `ow-21-lorentz-covariance` (Partial) lists no premises; `lorentz` is Conditional on PR-52, PR-74, PR-119, PR-16,
  PR-164.

## The experiment

**E21-A, a race of identified signals on one clock (link 7; serves rows 20, 26, 27, 29, 30).** Record sought: the round
cone that `thm:operational-cone-selection` returns, and the largest two-way speed over all channels. Preparation: a
Level 6 sphere with every gateway enrolled, where the chain ruler is flat to 0.21 percent, and the registered Level 6
sphere; stations on one large face as in the ruler test, with chains long against the separations. Observer A holds the
port-zero hand under one declared exposure per own committed record, and each of 24 reflectors holds a hand of its own.
Channels, each launched by A on a bit chosen after setup: J, the journal first receipt; F, a released long-wave pulse of
the seam field read by narrowband phase delay; M, a neutral stock on open bonds. Readings in A's own row: for every
reflector its two ranges, and for every channel the launch and the return on A's hand less the turnaround on the
reflector's hand. Comparison: whether the two-way time of a channel is one function of the chain range for all
reflectors, at two chain lengths, and which channel is fastest. Controls that can fail: J returns after twice the
first-receipt range and has to scatter against the chain range with the six-sided pattern of the ruler test (2/35 with
every gateway enrolled); with the curl switched off F has to vanish; booking on alternate appointments has to reverse
the order of M and F, as the row 29 record finds. Where: a new module of the collider on its ruler reader and field
stepper, with its replay saved; minutes.

**E21-B, reciprocal Doppler and the contracted reading (link 9; serves rows 02, 03, 30).** Record sought: the boost
hypothesis of the cone theorem and the transition of the null tests. A mover comes first: on one Level 1 launch compare
the single arriving after ordinary contacts with the launched stock's held reference through the joined-seam reunion
projector ([free body](../premises/free_body/README.md#scope)). Then A and the mover exchange ticks and each reads the
period ratio k on its own hand; two movers at a fixed comoving range give the endpoint records. Control: a clock that
follows the journal version reads k = 1 both ways. Complete Level 1 or Level 2 sphere, exact amplitudes. Link 10: the
decision on the phase of the coherent face step, then the delayed crossing of a face-free seam at two seam values ([seam
field on matter](../premises/seam_field_on_matter/README.md)).

## The challenge

The wording names inertial frames and boosted states. A reading of the row takes these as a state of the world that
exists apart from any reader and that a boost operator moves. In OPH a frame is a family of observers who exchange
signals and compare clocks, and a boost is the correspondence between the records of two such families. Half of this is
mathematics in hand: the records of a spherical screen are caps, their agreed order is containment, and the group that
keeps containment of caps is the Lorentz group of a Minkowski space with one time and three space directions. A chart of
that order places no observer at a chart point and is no description of space. That symmetry of an order of records is
the row's covariance once an identified signal with a round cone, a clock and a family in motion are read on the same
events.

## Answer to OpenWave

Row 21 asks for Lorentz covariance with no preferred frame, contraction and an operational bound on signal speed. In an
OPH universe the record of an observer on the spherical screen is a cap of it, and the order all observers agree on is
containment of caps, whose symmetry group is the Lorentz group. Proved: every observer gets one history under every
schedule, the agreed order is a finite causal set, and no journal delivery crosses more than one gateway per version of
the receiver. Measured on Reciprocal Seam: a chart with three directions keeps 90 to 97 percent of the agreed order, and
Lorentz transformations of the chart keep the chart's own order of every pair; two free wave trains of the declared
field give a clock and a ruler that converge to a boost. Not yet shown: one identified signal with one limiting speed in
every bearing on an observer's own clock, a freely moving body with a clock of its own, and a field value that changes a
charge's record. The six-sided front of journal deliveries is a property of the wiring that stores the records and bears
on none of these.
