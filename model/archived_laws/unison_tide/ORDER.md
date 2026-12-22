# What the causal set gives one observer

**2b · The receivers can reconstruct a shared order. Which order matters.** On all 16 settled Tide spheres the two inboxes reproduce the same version ancestry, the same hand-bearing events and the same ordered transfers. A causal graph that keeps only the links from one version to the next misses dependencies within a write. Counting versions also misses the physical volume calibration required by the OPH source clock.

[Data and examples](order.json) · [Two independent inbox reconstructions](order.py) · [Tests and intervention](test_order.py) · [Recorded motion](MOTION.md)

## A directly testable causal distinction

Read [L1-2502](records/L1-2502/), active write 14. At home 4 the first two records are codes 52 and 68. In local-first order they report
\[
 (1,2)\longrightarrow(2,1)\quad\text{with home 0},\qquad
 (2,1)\longrightarrow(1,2)\quad\text{with home 7}.
\]
Both partners retain the reciprocal copies. The double therefore passes from 0 through 4 to 7 before that write closes. The first contact is 0's last and the second is 7's last. These constraints make a simple control possible. Reverse just the first fair decision, keeping the other comparison signs and appointments. Now home 4 and home 7 meet with loads \((1,1)\). Home 7 ends with one instead of two. [Replaying the single recorded write](test_order.py) verifies all original endpoint loads before making this change. The changed sign is a counterfactual. It is not a second observation. No claim about the rest of a changed run is needed.

The public events \((0,14)\) and \((7,14)\) are incomparable in the graph of previous-version references. The two **contacts** are ordered through home 4's own record. A version bundles several events. It cannot stand in for every physical signal.

| Homes per trial | Trials | Active home versions | Matched contacts | Two consecutive transfers with these slot constraints |
|---:|---:|---:|---:|---:|
| 80 | 4 | 5,920 | 8,880 | 41 |
| 320 | 12 | 406,400 | 609,600 | 1,105 |

Every trial contains an example. Counts include vacancies moving in the same pattern. They are opportunities observed in the tapes and can overlap. They are not counts of identified particles.

## Constructing two orders after delivery

Each receiver independently reconstructs the opening, commitments and signed comparisons from [its own inbox](../unison/observer.py). The two receivers are homes 0 and 79 or 0 and 319.

1. Match the two copies of each contact using origin labels, the active count and the appointments of each partner. Order contacts by successive slots at each home and continue that order across writes. Take the transitive closure. The recorded appointment ranking increases in execution order within a write, and the active count increases between writes. Thus there is no cycle. Any interleaving preserving these local orders retains this relation. The counterexample above is a causal effect witnessed on one such chain. The full contact order encodes allowed dependence. Some comparisons do nothing.
2. For a [version commitment](../unison/versions.py) take the preceding root of the home and its three neighbours as parents. Reachability in this finite directed acyclic graph is the order of those references. The common stop test, within-write operations, shared corner measurements and private post-stop delivery need their own events or constraints. A hand outcome belongs to the version that records it. Restrict the **closed** order to the commitments with outcomes to keep the intervening paths. A path by itself does not show that an earlier sign caused a later one.

These constructions implement the distinction in the [least shared witnessed order theorem](../../../paper/reality_as_consensus_protocol.tex) and [its finite order formalization](../../../Lean/EventAlgebra/ObserverProtocol.lean). The two observers compare overlapping reports after delivery. Their receipt times, personal hand signs and fields of view need not coincide.

## What one observer can count

For the second order the path condition between distinct versions is exactly \(t'-t\ge\mathrm{dist}(i,i')\) with \(t'>t\), in the recorded neighbour graph. Each parent step crosses at most one edge and a same-home step fills any unused length. See [SourceNetLayeredOrder](../../../Lean/Geometry/SourceNetLayeredOrder.lean). It gives a diagnostic of the public graph without fitting a clock.

Take the open interval between two active versions of home 0 separated by g writes. Write \(B_i(k)\) for the number of homes within k hops of i. The interval contains exactly
\[
 \sum_{j=1}^{g-1} B_0(\min(j,g-j))
\]
versions. Compare the first such interval starting at write 1 with the last ending at the actual stop. On all 12 larger spheres the four spans below exist. The reference graph at each level has one digest across bookings.

| Span g | Interior versions | Hand readings in first interval, range | In last interval, range |
|---:|---:|---:|---:|
| 4 | 18 | 2–9 | 0–5 |
| 8 | 93 | 13–42 | 0–17 |
| 12 | 264 | 28–76 | 0–60 |
| 16 | 571 | 39–145 | 4–145 |

For example the two 16-write intervals on [L2-2503](records/L2-2503/) contain 94 and 20 hand signs. The matching intervals centred on home 319 have 615 versions each and 147 and zero signs. The records select different events as repairs change. Neither all versions nor only the hand signs have an established constant density per unit of reconstructed spacetime volume.

There is also a structural test. In the regular interior, before any path reaches an exceptional corner or leaves the flat parent patch, the dual lattice is honeycomb. The k-th shell has \(3k\) sites for \(k>0\). To count, the same orientation at distance \(2m\) is the radius-m shell on the triangular two-step lattice, with \(6m\) sites. For the opposite orientation at distance \(2m+1\), use coordinates whose three immediate neighbours are indexed by \((0,0),(1,0),(0,1)\). Their radius-m triangular balls have union given by \(-m\le x,y,x+y\le m+1\) on integer pairs. Counting by rows gives \(3(m+1)^2\) sites, and subtraction of the preceding union gives \(6m+3\). Hence \(B_i(k)=1+3k(k+1)/2\). The open interval has \(g^3/8+O(g^2)\) elements. With fixed mesh and sufficiently long spans the whole finite sphere instead enters the middle layers, giving linear growth. The table is realized on the actual finite graph, including exceptional corners.

This rules out the specific count-clock shortcut in a growing regular patch. With one common volume per version and elapsed time proportional to g, doubling a large short-patch span multiplies the leading volume by eight. A small four-dimensional Minkowski diamond with those clock assumptions would give sixteen. The same leading quartic scaling is required locally for smooth weak curvature. Restricting to a subset cannot supply positive fixed-density quartic growth on that same scale. This is a test of a proposed identification of **events and units**, not a bound on a holographic reconstruction using different events. The abstract causal set framework permits a wider class of orders. Continuum dimension estimators have sampling assumptions. See [Surya's review](https://arxiv.org/abs/1903.11544) and [Roy, Sinha and Surya on small diamonds](https://arxiv.org/abs/1212.0631).

## What to test next from one receiver

The [OPH spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) gives stronger conditional results. Its source-count clock needs a three-dimensional sample of identified sources, controlled coverage and common volume weights. See [finite cone bounds](../../../Lean/Geometry/SourceNetCausalCone.lean), [volume control](../../../Lean/Geometry/SourceNetVolumeError.lean) and [clock separation](../../../Lean/Time/SourceCountClock.lean). In the [FLRW construction](../../../paper/tex_fragments/SOURCE_NET_FLRW_RECORD_DENSITY.tex) conformal scale cancels from the link test. The scale enters through weighted counts. Flat and expanding conformal descriptions can therefore agree on every such link.

For a local reconstruction start from independently identified sources, returns on the same hand, frequency ratios and two angular comparisons. Use [the finite surface-history reconstruction](../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean) only after the panels give calibrated, matched lines and the source-distance Gram matrix has three resolved directions. An observer can reserve a return from a new bearing and a later frequency shift to distinguish expansion from a changing detector clock. Another observer can repeat this on their own history and compare the matched events. A de Sitter fit must also distinguish an increasing surveyed range from increasing separation of the sources. [Single-worldline de Sitter response functions](https://arxiv.org/abs/1109.4942) suggest comparison targets once the detector and time are established.

For gravity, require a change of an independently read source to predict both a clock or trajectory change and a light return. For particle identification, track the same excitation and ask which independent interventions change its measured responses. The [current-algebra theorem](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex) needs faithful reversible responses and closure. The [two- and five-level hand comparison](../unison/ports/INTEGRATION.md) explains why unprogrammed signs alone do not select the carrier. An order that is identical for the two implementations cannot distinguish them either.
