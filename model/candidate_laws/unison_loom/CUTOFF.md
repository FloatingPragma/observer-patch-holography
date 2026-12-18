# Can the same clock time both the hand and the loop?

**A conditional 3+1D construction works for local comparisons.**
Four settled Loom histories admit a common rule for assigning
positions and times to their recorded appointments. In each history
the *same* positions and appointment offsets fit expansion, no
expansion and contraction. An observer can recenter the construction
at their home. The records do not yet tell that observer which world
to use.

**Three spatial coordinates are minimal in one class of readings.**
Assume fixed comoving homes, a flat optical distance, the observed
one-write imports and no direct flight between paired opposite homes
in two writes. Even changing the clock and the processing delay at
every event cannot put those comparisons in a plane. The last
assumption matters. We can check the missing routes in specified
lists. A physically allowed direct signal could go unrecorded.

**The clock is a real restriction.** The direct identification of
hand modular time with the de Sitter clock is disfavoured by 3,250
signs on this reading. The [clock comparison](CUTOFF_CLOCK.md)
uses the same opposite pairs. It gives no decisive result for 0
alone or for hands that stayed put. The constructed expansion uses
a separate conversion. The light cones alone give no evidence of
gravitational response.

[Plan in stages](CUTOFF_PLAN.md) · [Event positions](cutoff_events.json)
· [Early chart and detector failure](CUTOFF_METERS.md)
· [Finite lemmas](Cutoff.lean) · [Geometry checks](test_cutoff_events.py)
· [Clock checks](test_cutoff_clock.py)

## 1 · What actually happened

Use the [four 320-home settlements](manifest.json) of the unchanged
[Loom law](law.py). Each starts with random loads. The two recipients
0 and 319 have identical active commitments on each sphere.
The [reader](cutoff_paths.py) checks the manifest digest
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`,
both receipts, home payloads and the prefix hashes. The three
appointments per home have matching ends. Terminal consent, sealing
and delivery have no assigned duration here. The construction is
conditional on admission of the recorded active versions. The
[global stopping comparison](CONSENT_ORDER.md) would need its
own timing to include it as a signal.

| Settlement | Active writes | Measured signs | Homes on the convex hull of the new chart | Is 0 on it? |
| --- | ---: | ---: | ---: | --- |
| L2-6093 | 165 | 2,829 | 123 | No |
| L2-7093 | 87 | 2,161 | 125 | Yes |
| L2-8093 | 66 | 2,323 | 108 | Yes |
| L2-9093 | 44 | 1,861 | 112 | Yes |

On L2-6093 home 208 recorded plus at its first write. At home 0
the appointments are with 16, 3 and 64 in that order. The first
root at 0 depending on 208's first report is at 24. Put the
two homes in the new expanding chart and let a direct light pulse
leave at the first boundary. It could arrive by 4. No such arrival
was measured. The difference between 4 and 24 is why the decoder
has to describe the actual comparisons and the time spent waiting.

## 2b · Four labels suffice to exclude a plane

For each local label n let C be the latest optical arrival admitted,
T the event time and E the broadcast time. Assume a common cutoff
for that event, one broadcast per packet and \(C\le T\le E\).
Allow different values for every home and label. Times at a home
increase. Use light speed one and fixed Euclidean distances d.

* For a parent import from i at n into j at n+1 require
  \(E_i(n)+d_{ij}\le C_j(n+1)\). This includes local storage.
* Pair i with its opposite u by the [certificate](cutoff_dimension.json).
  For a two-write miss assume \(C_u(n+2)<E_i(n)+d_{iu}\).
  The dimension argument uses n equal to 1 and 2. The clock
  argument repeats the comparison later.

The pairing is an involution preserving the recorded neighbours.
The eigenvectors used to find it can be discarded after checking
the lists. Start a possible influence at any home. Carry it through
all ordered appointments of a write and then to every holder of
each affected corner. Even allowing each such step in reverse
and mixing directions across successive writes, every opposite
still needs at least three steps in these four histories.
[Computation](cutoff_response.py) · [Independent check](test_cutoff_events.py).
This supplies a route test. It cannot establish the physical miss
without the additional hypothesis above.

Consider an edge ij and its opposite uv. Write \(d=d_{ij}\),
\(g=d_{uv}\), \(r_i=d_{iu}\), \(r_j=d_{jv}\).
A packet from j at 1 reaches i by 2 and misses v at 3.
A packet from u at 2 reaches v by 3 and misses i at 4.
Eliminating the two emission times gives

\[
 2d\le C_i(4)-C_i(2)<r_i+r_j-d-g.
\]

The first inequality follows by importing from i to j and back.
Start at u instead to place \(2g\) below the same upper bound.
Thus \(2(d+g)<r_i+r_j\). Every \(r_i\) is positive.
Indeed if the paired positions coincide, the triangle inequality
gives \(r_j\le d+g\), contradicting this strict bound.

Write \(v_i=x_i-x_u\) and similarly for j. Then
\(2\|v_i-v_j\|<r_i+r_j\). The squared norm on the left before
doubling equals
\((r_i-r_j)^2+r_ir_j\|v_i/r_i-v_j/r_j\|^2\).
Consecutive unit directions differ by a chord strictly below one.
In a plane their shorter turn is strictly below 60 degrees.

Now count crossings of a ray avoiding the finitely many directions.
Join adjacent directions on the unit circle by the shorter arc.
The 23-edge path from 0 to 208 followed by its opposite has odd
winding. Its two halves have identical signed turns and each
connects opposite directions. Yet its edges modulo two are the
sum of six pentagons and 75 hexagons listed in the certificate.
Each cycle turns strictly less than a full revolution in absolute
total length, hence winds zero times. Crossings modulo two add
regardless of orientation. This contradicts odd winding and
excludes a plane or line. This is a finite antipodal argument
related to [Tucker's lemma](https://amj.math.stonybrook.edu/html-articles/Files-2015-2024/16-45/).
It leaves curved two-dimensional distances open.

The earlier eight-label route in the certificate uses neighbouring
sources that miss the opposite by four labels. It needs stronger
absences. The four-label argument above supersedes it.
The [Lean file](Cutoff.lean) checks scalar inequalities, the norm
bound, integer winding facts and the boost identity. The graph
certificate, its connection to the records and the winding argument
here complete the reasoning outside Lean.

## 2a and 2b · One placement for the measured operations

The [construction](cutoff_events.py) takes the appointment lists
and corner incidence, with a starting chart from parent lags.
It searches separately for each settlement. All 962 positions
are free to move. It uses no sign values, trace amplitudes or
private trajectory. Numerical minimization proposes a solution.
The [independent verifier](test_cutoff_events.py) reconstructs
the arrows from the lists and checks the rounded integers.
There is no uniqueness or minimal parameter claim.

Put a clock boundary at each home at the end of each active write.
Align the boundaries for this construction only. Each of the 480
comparisons and 162 loop readings has a shared position and a
fixed optical offset after the preceding boundary. All offsets are
strictly between 0 and 0.84. A hand and the current load follow
the home list through the shared appointments in order. An exchange
can redirect a hand there. The force uses the opening links, so a
loop can feed its incident appointments before their link updates.
The updated links feed the next loop. The first opening contrasts
and initial links are part of the joint preparation. They may be
prepared before the timed interval. These are allowed local
computations with storage. No bound on processing cost is measured.

| Required communication | Checks per write |
| --- | ---: |
| Leave home, visit three appointments in order and return | 1,280 |
| Carry each updated link to its two next loops | 960 |
| Carry loop information to each incident appointment | 960 |
| Deliver each shared loop result to its holders | 960 |
| Import previous neighbour roots, counting each symmetric distance once | 480 |

All 4,640 inequalities per settlement hold at optical period 0.84.
Each time difference is positive and its square exceeds the
squared distance. Increasing the period up to 1 preserves every
arrow. All 160 opposite distances exceed 2. Thus the required
misses hold too. The checks cover every repetition by these
extrema. There is no claim that every unlisted pair is spacelike.
An oblique Lorentz boost of speed 3/5 along (1,2,2)/3 preserves
all checked cone signs exactly. This checks a change of local
conformal frame. A moving detector still needs a measured comparison
of elapsed proper times.

### Control without the opposite misses

There is an explicit alternative for all four settlements.
Keep every time and every comparison. Put site number m
at distance m times ten to the power −7 from a point
on a line. Use the file order, with sites 0 through 961.
The entire line segment has length 0.0000961. The shortest
time available on any required arrow at period 0.84 is
0.000518 across the four lists. Every hand visit, force
calculation, loop copy and parent import still fits. A direct
pulse to the opposite home would now fit easily too.
No sign probability changes under the stated analyser.

Even the small time margin follows from the integer files.
For every arrow i to j in [the reader](cutoff_events.py)
subtract offset i from offset j and add 840000 if it crosses
a boundary. The minima in file order are 580, 518, 881 and
529 millionths. This control explains exactly which missing
measurement carries the lower bound on dimension.

### Three possible scale histories

For the three readings use successive optical periods
\(b q^j\), starting at j zero for the first active write.

| Reading | b | q | Log growth per proper period |
| --- | ---: | ---: | ---: |
| Expanding | 1 | 0.999 | 0.00100050 |
| Steady | 1 | 1 | 0 |
| Contracting | 0.84 | 1.001 | −0.00099950 |

The contracting case uses a different initial optical unit.
The extrema stay inside the proved interval over all active
writes. For constant proper period P, flat de Sitter slicing
with \(HP=-\log q\) gives exactly the first sequence by
integrating the reciprocal scale factor, after fixing the
initial length unit. The [paired clock](PRODUCT.md) needs a
separate correspondence. Nothing here fits H in SI units.

For home i translate every position by \(-x_i\). The direction
to j is the normalized difference and the proposed proper
range is \(a(\tau)\|x_j-x_i\|\). Shared events agree under
translation. At homes on the hull a plane through the observer
leaves the other homes on one side. The construction gives
neither an observed population throughout the ball nor an
isotropic sky. A growing surveyed region, expansion of material
ranges and a gravitational response remain distinct questions.

## Replay the comparison

Run from the repository root and open the local HTML file.

```sh
python -B -m model.candidate_laws.unison_loom.cutoff_view loom-cutoff.html
```

The [reader](cutoff_view.py) rechecks the archive and positions.
Select a home, sender, chart and write. The colours show which
first roots the selected home imports. The signs are actual
readings at the selected home. The displayed elapsed modular time
uses a fitted rate across resets. It is a calibration. A write
number alone supplies no proper duration.

To regenerate the calculations run the following modules in order.
The chart search may give another valid rounding on another machine.

```sh
for step in paths replay clock channels dimension atlas response events origin
do
  python -B -m "model.candidate_laws.unison_loom.cutoff_${step}"
done
python -m pytest -q model/candidate_laws/unison_loom/test_cutoff_*.py
cd Lean && lake env lean ../model/candidate_laws/unison_loom/Cutoff.lean
```

**Next discriminating comparison.** Time two identified signals
over the same route with a calibrated bound on waiting. Compare
the intervals at a sender and a receiver on independent hands.
The proposed growth predicts a change in their ratio. This
[existing comparison](GAP_CLOCK.md) still permits a range of
delays. A further clock or orbit response to a change in an
identified source would be needed for gravity.
