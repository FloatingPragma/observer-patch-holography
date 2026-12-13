# What can an observer infer from its own clock?

13 December 2026 · [Registered v4](../../SPEC.md) · [Source actions](ACTION.md) · [Remote receiver](RECEIVER.md) · [The two strict pairs](GROUPS.md) · [Change detector](CHANGE.md) · [Visitor](VISITOR.md) · [Plan and sequence of tests](PLAN.md) · [Independent checks](test_observers.py)

**One commit is already one tick.** A receiver can identify a round trip by counting recurrences at its own port. In a separate charged experiment, four return probabilities at one receiver determine how much electric phase accumulates while each link waits. Both results use the registered release schedule. Neither requires a universal clock zero.

The [two strict openings](GROUPS.md) give the same early loss even after the receivers allow the companion to change location. No adjustment to timing units, internal colour or relative preparation phase fixes that loss on the tested contacts.

## What it means to move

Keep the identity test and the ruler fixed. At different events ask what range, bearing or other relation one observer can establish to the other. Two records determine a change over an interval. Constant range can hide transverse motion. A single changing range can also reflect a changing turnaround time.

In a differentiable effective spacetime two timelike paths through one event give a local relative velocity using the metric and a local frame. At distinct events a comparison needs a convention, for example a radar protocol or transport along a stated path. Positions at two readings give an average in that frame. A finite causal order alone supplies neither that frame nor a unique derivative. A sequence of named commits in the consensus order **does** supply the observer's elapsed count. The registered releases append new records beyond the sealed initial journals.

The [native observer](../../../reciprocal_seam/SPEC.md) reads, compares, updates and commits. A mobile signal can carry one private answer without carrying a record of its own elapsed duration. The [earlier frame comparison](../../../reciprocal_seam/spacetime/MOVING_FRAME_COMPARE.md) illustrates the distinction between ordering and a frame choice. No velocity in metres per second is claimed here.

## A ruler from the return, even with unknown delay

Start each trial on a tree of the registered comparison. In a sweep of P matched counts each contact acts once, in a fixed slot. P is observable locally by timing two successive visits to the same port. Use a single colour 2 among colour 1 holders. At the chosen target a supplied detector checks for 2 and immediately replies with 3 on first detection. A source checks for 3 on fresh terminal trials. The detector acts at the comparison boundary with no extra count. The reply has the same electric charge. No other 3 is present. Hold fixed compatible exterior readings. The common electric phase drops out. The detector, the matched release and the opportunity to repeat the comparison are supplied.

For the first possible return let s be the first slot of the path at the source (1 through P) and d the number of edges of the unique path. Then

    first positive return count r = s + d P
    recovered range = floor((r − 1)/P).

**Why.** There is no earlier route on a tree. For each pair of consecutive edges the outward wait to the next slot and the inward wait in reverse sum to P. At the far end the last edge recurs after P. The d−1 complementary pairs and that last wait give dP. A detour across an off-path edge and back needs a whole sweep and misses the first possible continuation. Every direct transfer and every required stay has positive weight. This also proves the first-return argument for a single edge. [Scalar Lean checks](Records.lean)

Each necessary transfer or stay in a meeting of the marker with the background costs a factor 1/2 in probability. The first reply has probability 2 to the power −(2d+b), where b counts earlier source contacts in the first sweep and off-path contacts at the other path holders. Each such off-path contact occurs once across the two waiting intervals at that holder. Distinct first detections are recorded separately. The [integer calculation](echo.py) evolves the actual branches with the two gate coefficients (1−i)/2 and (1+i)/2. It detects the first positive weight before looking up the path. [All 186 directed pairs](echo.json) agree with [direct matrix evolution](test_observers.py) on the three-holder path and the two overlapping ten-holder layouts. The smallest first weight is 1/65536. The first positive **probability** is an ensemble statement. A single first click can arrive later.

| Sender | Responder | First detection | First return | Probability | Range |
|---|---|---:|---:|---:|---:|
| 0 | 16 | 2 | 4 | 1/8 | 1 |
| 0 | 12 | 3 | 6 | 1/16 | 2 |
| 12 | 0 | 2 | 5 | 1/16 | 2 |
| 0 | 16 with one extra sweep | 2 | 6 | 1/8 | 2 apparent |

The silent control never returns a 3. A delayed reply is stored and injected one full cycle later in a separate instrument control. First return time alone cannot tell the last row from the second. The calibrated weights can in this example. The same two camera leaves 1553065112 and 1553065139 give round trips of 13 and 15 counts in the two different trees, each at decoded range two. The periods are five and six. Specifying a different active tree can change the period. This is a supplied difference in release protocol.

### Eliminating an unknown common delay

Use each leaf i as a station. At a fixed placement x the reported ranges are d(i,x)+k where k is an unknown whole number of sweeps common to the replies at this placement. Read a co-located delay directly. At a later placement y let the new delay be k′. For each station subtract its earlier reading. For the largest and smallest differences H and L,

    measured displacement d(x,y) = (H−L)/2
    change of reply delay k′−k = (H+L)/2.

The triangle inequality bounds all changes. Leaves on the two sides of the x–y path attain both bounds, including a leaf endpoint itself. For coincident placements all changes agree. Removing any leaf makes that leaf indistinguishable by these times from its adjacent node with one extra delay. This proves minimality for resolving all placements with arbitrary common lag on this tree by these range readings. An error ≤ ε on each change gives error ≤ ε in either estimate. Four independent endpoint errors of size ε give at most 2ε. An error of less than half a tick suffices to round an identified integer arrival. Detecting sufficiently rare outcomes is a separate requirement.

The [panel](motion.json) recovered both quantities in all **1,881** ordered comparisons of placements and delays 0, 1 and 2, including 657 using only remote responses. These are exhaustive cases on three finite instruments. Their weights give no population statistic. Multiple antennas with independent unknown delays or motion during a flight fall outside the inference.

### A moving answer on the same release

On 0–16–12, resolve the presence of colour 2 or 3 without learning which one. Record the holder at counts 2 and 3. Ask for the private answer at the end in either of two bases. In [one quarter of all launches](motion.json) the records at 0, 2 and 3 read 0 → 16 → 12. Their previously surveyed ranges from 0 are 0, 1, 2. Each nonzero history preserves the answer in either basis. The full evolution and the presence projectors act identically on 2 and 3, so the conditional action on that two-level memory is a scalar times identity. This proves both protection and a limitation. That private memory alone has no rotating hand.

Copying its private name loses half the answers in the other basis. Merely recording its location at 2 and 3 raises the probability at 0 at count 4 from 1/8 to 3/8. These are monitored histories, with the range measured separately. The [free persistence proof](../../openwave/row_04/SCOPE.md) uses terminal trials. These records distinguish an answer reaching new holders. A coherent relay with the same readings would remain indistinguishable. Establishing the motion of a clock-bearing observer would also require identifying its continuing memory and its own ordered commits.

## A clock check using the charge itself

The [prior active calibration](../common_source/price.py) recovers the exchange angle g and the coefficient of the squared electric reading using transfers and signs on isolated links. Use the [existing preparations](../repair_geometry/SIGNALS.md) with a negative lower at 16, neutral upper and vacancy at 0 and 12, in their even and odd combinations. The contact to 12 acts first. At each stop ask only if 16 reports the lower. Write a,b for the active stay and crossing amplitudes for a lower at 16, as in [the calculation](phase.py). The active gaps on both links agree on each preparation. Let x and y be unknown unit phase factors on the inactive right and left links. Let η be 1 or exp(−2ig) for even or odd.

    P₃ = |a³ + b² η x|²
    P₄ = |a|² |a³ + b² η (x+y)|².

The first two contacts leave central amplitude a² and right amplitude bηx. The third gives the first displayed comparison. Returning from the left adds ab²ηy at the fourth. For each stop write the divided probability as |u+vz|². Subtract |u|²+|v|². The two parities give linear rows 2(Re(u* v), −Im(u* v)) on the real and imaginary parts of z, with * denoting conjugation. Solve first for x and then for y. Each successive two-row matrix has nonzero smallest singular value on the tested preparations. Count three alone cannot detect a missing left phase.

On blank links the measured probabilities were (.079996, .179752) and (.267242, .367059). The recovered factors are both exp(−i/12). Reversing the active gaps reverses both angles. Suppressing either or both waiting phases while retaining the same visit sequence recovers exactly the suppressed offsets within numerical tolerance. [The predictions](phase.json) agree with the six-word release calculation for the three locations at 5, 8, 16 and 37 to within 2 × 10⁻¹². These later counts were withheld from the inverse. Earlier centre readings were known. A phase only identifies an angle modulo a turn. Constant per-link response and the active calibration are hypotheses.

With active calibration exact and absolute error e per input probability, the first complex error is bounded by √2 e divided by the observed least singular value. For the second solve let r be that bound times |b|². The error per divided row is at most e/|a|² + r(2(|a|³+2|b|²)+r), by the triangle inequality on the change in squared amplitude. Use the same singular-value bound again. At e = .0001 the blank-link bounds are .000400 and .003712 on the complex factors. These bounds describe sensitivity. Laboratory uncertainty would need a separate measurement.

## What can be decided locally before release?

For a preselected pair of successive edges A–B then B–C keep both local primary sequences and the overlapping free order. Each free exchange waits for its own primary visit. As soon as the confirmed primary records show two singles and neither end could have acquired a vacancy from any earlier exchange, the pending primary guards there are quiet on every branch. One can evaluate the exchange early. Otherwise wait until both ends finish their primary comparisons. Carry forward a guarantee of single occupancy only across two guaranteed singles. This test uses the confirmed records and possible branches, without measuring an intermediate label. It is conservative.

To verify equivalence, slide the early operation forward across disjoint operations and quiet visits at either single. Refresh eligibility after each primary report. Those pending quiet visits read unchanged loads and act identically. The two free operations keep their relative order. Keep the [idle phases](../repair_geometry/schedule.py) and the terminal count. This preserves the primary load records and the specified terminal comparison. Logging an earlier event as a real observation would change the causal history. No additional port booking or independent field step is moved in this argument.

* The [audit](onset.json) found 11,774 eligible two-edge paths on Levels 1–4. In one allowed dispatch, 8,388 first operations could precede the second primary visit and 5,657 second operations could precede a remaining local obligation. Refreshing the certificates accounts for 781 of these opportunities. On 513 paths the second pre-exchange report alone would allow an early operation that the propagated certificate withholds. A withheld operation need not change an outcome.
* On the verified Level 3 path 113–115–112–88 use a new vacancy, two neutral uppers and a double. The priorities are 1, 2, 27. Keep other services at 88 quiet. After the first two primary visits, a transfer on 113–115 can leave a vacancy at 115. Acting next on 115–112 before 112–88 then raises that strict probability from zero to 1/4. A stale report of two singles at 115–112 would miss the change.
* On the all-colour path the load tests permit both overlapping orders. Reversing their priority changes the probability at 12 after two counts from zero to 1/4. Keep the existing priority. The test determines what may commute. Selection of the released region, repeated visits and their activation remain supplied.

## Units and replay

The [clock convention](../../../reciprocal_seam/clocks/UNITS.md) leaves one overall SI scale free even given a light comparison. Rescaling a native tick and its length unit together leaves every measured ratio here unchanged. To report seconds requires an independent frequency or duration identification. To infer metres through the [SI definition](https://www.bipm.org/en/measurement-units/si-defining-constants) also requires an identified light signal and a checked relation to this ruler. A colour reply has no such identification here.

[Source release and all manifest digests](../repair_geometry/README.md#replay-and-provenance). The two layouts share the same strict openings in the previously checked camera window. All new results are simulated measurements or mathematical consequences. No new universe was produced. The optional Collider check regenerates the original Level 1 wiring. From RER, omit `--mounted` for the deposited inputs.

    m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock
    x=model/candidate_laws/reciprocal_seam_v4/research/observer_clock
    for r in phase echo motion onset charged groups early action weights matter joint receiver visitor change; do
      .venv/bin/python -B -m "$m.$r" --mounted
    done
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true "$x"
    .venv/bin/python -B -m "$m.audit_gram"
    (cd Lean && lake env lean -DwarningAsError=true "../$x/Records.lean")

[Lean](Records.lean) checks the complementary waits, finite sum, error arithmetic and transfer bounds under their stated premises. The path argument, quantum preparation, schedule and detector identification are separate. Numerical replay uses the [candidate tolerance](../../runner.py).
