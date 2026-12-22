# What the Arc and Weave observers agree on

**1 · Repair, 2a · measurements and 2b · shared history.** References C and M
mean [Consensus](../../../paper/reality_as_consensus_protocol.tex) and
[Microphysics and synchronization](../../../paper/screen_microphysics_and_observer_synchronization.tex).
The theorem labels below occur in both the public texts at `aa211021c`
and the working papers. The Lean results concern the indicated abstract
maps. The correspondence to these implementations is an additional argument.

## The shared observations

For each sphere, [reconstruct](../unison_dwell/read.py) the active journal at
homes 0 and N−1 from [delivered origin packets](../unison/observer.py).
All fourteen pairs agree on the active digest and have distinct local seals.
These are two deliveries from one simulation. Each delivery checks continuity,
[mirrored load tuples](../chime/sphere.py), common copies of the ordered
pointer pair and corner bundle, consent, hand read mask and version roots.

| Received series | Spheres | Active passes | Strict contacts | Active signs |
|---|---:|---:|---:|---:|
| [Arc](../unison/round_screen/law.py), including its three L3 launches | 6 | 617 | 590 | 46,551 |
| [Weave](manifest.json), no launch | 8 | 1,175 | 214 | 13,477 |

Sum T and nonzero active hand entries from `receive(folder)`. Count the
input pairs differing by two and divide by two for their two copies. This
equals the smaller opening count of vacancies and doubles on every run.

## Which orders give one answer?

* **M `thm:fair`, `prop:coherent`.** Restrict to the load transaction and
  its record. Both laws use the sign of √s(lo−hi)/2, a fresh standard normal
  independent of the common reading and prior loads under the ideal noise law.
  This gives the symmetric closest split at fixed sum. The four recorded
  digits distinguish inputs and outputs. The extension by sharp load
  projectors dephases distinct incoming loads. The executable samples
  classical loads. The whole meter and hand instrument has extra inputs.
* **C `thm:pass`.** Fix ballots and index randomness by operation. In each
  pass a ready contact has completed predecessors at both ends. Two ready
  contacts are disjoint. Include the hand in the endpoint data of
  [MultiRoundDAG.one_outcome](../../../Lean/Geometry/RepairEventJournal.lean).
  After fixing the position readings and central turn, opposite pulses
  and conditional exchanges in [Weave](law.py) commute across disjoint
  contacts. After all three visits, read and reset changed hands. Each
  transfer takes the gaining home's end-of-pass sign. Arc uses plain
  transfers. Conditional momentum shifts add, and each like-quadrature
  layer commutes. Keep the [stage order](../unison/candidate.py), including
  rate, drift, closing comparison, consent and commit. Induction covers
  legal linear extensions. [Two layerings](test_forward.py) reproduce
  L1-7302. Changing ballots or interleaving different stages lies outside
  the proof.
* **Stopping.** A strict contact lowers squared load sum by two. Other
  contacts preserve it. While both extremes remain, a shortest path between
  them has singles inside. Holding other odd allocations and advancing one
  extreme along that path forces a strict contact within finitely many passes
  with uniformly positive probability on this finite graph. Thus settlement
  is almost sure, with T=0 allowed. Strict descent alone gives no bound on
  the intervening passes. M `prop:lasting`, `prop:gauss`, `thm:step`
  require further persistent labels or electric and magnetic registers.
  Neither the hand swaps nor the driven scalar supply those hypotheses.

## What order and time are shared?

C `def:patchnet`, `thm:journals`, `prop:receipt-order`, `cor:shared-order`.
Identify equal origin and version keys, reversing endpoint roles where
needed. The self and neighbour [active hash references](../unison/versions.py)
give exactly m + d(i,j) ≤ n through T by walks with waits. This is the
reference order. Intra-pass dependencies and network-wide consent can
carry influence farther. After T, fixed origin packets flood one hop per
delivery. The first empty check seals receiver i at T + eccentricity(i) + 1.
The seal sign stays local. See [layerPrec_iff_reflTransGen](../../../Lean/Geometry/SourceNetLayeredOrder.lean)
and [shared_order_least](../../../Lean/EventAlgebra/ObserverProtocol.lean).

M `prop:clocks` and [ClockComparison](../../../Lean/Time/ClockComparison.lean).
On a seam, encounter t has local counts 3(t−1)+slot at either end. Two
matches fix unit slope and the slot offset. Every later mirrored pair obeys
that prediction by fixed ballots. This calibrates appointment counts.
It leaves physical tick duration and transported hand phase open. M
`thm:checkpoint` also requires the accessible state, interfaces and future
instruments. Equal public digests alone give no restart theorem.

## Conditioning and maximum randomness

C `prop:records`, `prop:relative`. Shared records give commuting events.
Use positive-probability bins for continuous reports. Agreement extends to
the shared record algebra. An extension to a private algebra requires
agreement of states there. [Lüders repeatability](../../../Lean/EventAlgebra/Lueders.lean)
holds before reset for the ideal projection. Arc's two-level hand and
Weave's five-level hand sample Born signs and immediately reprepare.
The first sign cannot distinguish a Lüders branch from concealed refinement.
**Next comparison** in a changed instrument would delay reset, prepare a
coherent pair of orthogonal rays in Weave's rank-four minus space and
recombine after minus. The original superposition returns with probability
one under ideal projection and one half under refinement in that pair.

**A3.** On completed active copies including all openings and their joint
record, take the [Arc reference](../unison/round_screen/ENTROPY.md) with
uniform independent loads and every other conditional kernel fixed to
the respective law. For C opening nonsingles the likelihood ratio is
(15/7)ᴺ 5⁻ᶜ even at T=0. Thus for competitors with Eρ C ≤ 2N/7,

    D(ρ‖τ) − D(σ‖τ) = D(ρ‖σ) + log(5)(2N/7 − Eρ C) ≥ D(ρ‖σ).

This gives uniqueness on that determining cover with positive weights.
[GlobalObjective](../../../Lean/InformationProjection/GlobalObjective.lean)
treats finite KL objectives. The displayed ratio supplies the stopped
record argument. The budget, reference and dynamics are premises. Arc's
hotter-reference intervals do not transfer. A Weave analogue must retain
the contrasts and hand signs, subtract **signed** drives and impose the
duration and conditional second-moment constraints anew.
