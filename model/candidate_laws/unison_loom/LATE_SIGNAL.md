# Can late repair choices reach a distant observer?

**2a · Yes, with shared settings.** In four 320-home settlements
the two receivers can identify 22 concealed binary choices from
loop measurements made away from the sources. The recorded
combination beats every other one of the 4,194,304 assignments
in this comparison. Restricting the detector to home 0's own
corners leaves evidence of dependence but loses reliable decoding.

**2b · This limits an expanding interpretation.** In a proposed
comoving chart, some of that information reaches reports that
should be out of causal contact. The test below allows free radial
positions, includes both angular descriptions and needs no
identification of a first arrival. It excludes particular clock,
locality and distance assignments together. A smaller initial
region, a different clock conversion or a nonlocal description
of the detectors remains possible.

[Plan in stages](REPLY_PLAN.md) · [Settlements](manifest.json)
· [Arrival and response times](REPLIES.md)
· [Free clock conversion](OUTER_SKY.md)
· [Finite geometry in Lean](LateSignal.lean)
· [Tests of both service orders](test_late_signal.py)

## Inspect an individual choice

From the repository root run
`python -B -m model.candidate_laws.unison_loom.choice_view loom-choices.html`
and open the file offline. The [builder](choice_view.py) checks
the displayed source measurements against the two deliveries
and loads the [scores for every alternative](local_choices.json).
On L2-8093 start with the recorded choices. They rank first
with shared reports and 28th of 64 with home 0’s detectors.
Change the allocation at write 8 and compare the two ranks
again. The displayed source measurements stay fixed throughout.

![Changing one repair choice while holding the reports fixed](loom_choices.png)

## 1 · A bit that does not change later loads

Use the [Loom rule](law.py) without modification. Read the
[delivered records](../../archived_laws/unison/observer.py) of homes 0 and 79 on
L1 or 0 and 319 on L2 after full settlement. Verify the manifest
receipts, including the active commitment. The events use local
origin write numbers. The start of write 1 at each origin is
label 0 for the clock hypothesis below. Equal labels as common
times are a hypothesis. The two inboxes agree on the measured
reports. Their final delivery times differ.

Consider seam 164 between homes 161 and 172 in L2-8093. At
visits 8 and 9 the first home gained one and gave it back.
On the opposite result of the first comparison it would have
gained zero and returned zero. Both alternatives restore the
same load configuration at the end of visit 9. The two field
histories can differ afterward. No alternative history is
counted as a measurement.

Here is how to select such comparisons without favouring a bit.

1. Use blocks of writes (2,3), (4,5) and so on. The first
   opening initializes the links. All the selected launches are
   later. At the start of each block choose edges greedily by
   odd initial sum first, then increasing sum of the two slot
   numbers, then edge index. Skip an edge if one endpoint is
   already used or neighbours a used endpoint. This makes an
   induced matching.
2. At the actual first visit on a chosen edge require an odd
   total. The sign of the opening difference selects which
   end gets the extra unit. Its two signs are equiprobable.
   Reverse it. At each endpoint require that both intervening
   comparisons preserve their own gains under the opposite
   choice. Check the ordinary [two-site equation](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py)
   with the same other signs. If the held load changes by d,
   the alternative output must differ by d as well.
3. The other partners then receive exactly their original
   gains. At the next visit the sum is unchanged. The same new
   sign therefore gives identical final loads. The two changed
   gains have offsets d and −d. Require both stop flags to agree,
   including the worst possible vacancy and double counts at
   the intermediate boundary. Each block passes for every
   combination. The [independent check](test_late_signal.py)
   exhausts each block under both legal batch orders. Since
   blocks rejoin, this checks their Cartesian product.

Reversing a retained choice preserves its eligibility. No other
candidate in that block touches either endpoint or uses its
changed comparisons. Every subsequent block starts with the
same loads. This gives commuting sign flips on the ideal
independent Gaussian differences. Later changes to hand
probabilities and the journal digests are possible. Neither is
used to select the words or score their field predictions.

| Settlement | Odd candidates | Retained over history | Retained in 8–22 | Distant corners |
|---|---:|---:|---:|---:|
| L2-6093 | 515 | 34 | 10 | 78 |
| L2-7093 | 396 | 27 | 7 | 107 |
| L2-8093 | 400 | 25 | 9 | 96 |
| L2-9093 | 314 | 10 | 4 | 126 |

Across all 96, the sign of closing minus mean opening agrees
with the allocation bit 65 times. The one-sided binomial tail
at one half is 0.000338 or less. The sign of the mean opening
before the allocation gives 45. The difference of the closing
and next mean opening gives 51. Under a no-response comparison
the current sign is fair given previous choices and the current
independent detector errors. Earlier launches can still affect
later baseline readings. The counts test this sequential
comparison on the fixed exchangeable design.

[Extraction and scoring](later.py) · [Event addresses and readings](later.json)

## Which information does the predictor get?

Remove each tested bit from its two transfers by subtracting
the bit on its first visit and adding it back at the next one.
This common ledger, the selected addresses, mesh and the **first**
opening differences are the settings. Restore each candidate
word in turn. Withhold the actual bits, changed local loads,
later comparison values, all hand signs, hashes and measured
loop values from the [propagation calculation](field_tag.py).
For the three-bit test, group the selected bits in selection
order modulo three and reveal within-group exclusive-or
differences. This leaves eight equally likely words per sphere.
For the finer comparison hide the first six bits separately,
or all four on L2-9093, revealing the rest. These words need
no within-group key.

A receiver compares each predicted sequence with the same four
loop quadratures y using score \(-\sum|y-\mu|^2/6\).
The settings come from the agreed journal after delivery.
This is a retrospective identification with auxiliary information.
The receiver has the actual answer for verification. The score
code uses that answer only for comparison and audit.

**Null being tested.** If, conditional on these invariant settings,
the selected measurements jointly convey no information about
the hidden choices, the assignment is uniform even given the
measurements. Count the assignments scoring at least as well,
including ties within \(10^{-8}\) nat. This rank test would still
be valid with an inaccurate fixed predictor. The 4,194,304
assignments are alternative labels on four deliveries. They
are not independent simulated universes. A common cause of the
bits and detector errors, anticipatory conditioning or an
unaccounted alternative channel would change the physical
interpretation of a rejection.

**Timing.** For the first panel use launches at writes 2–22
and measurements through 24. Outside every incident corner the
actual three-bit words rank first jointly out of 4,096, including
if the first three potentially informative samples at each
location are omitted. At the earliest graph arrivals alone the
rank is 2,960. Zero loop force makes the remote predictions
identical on the complementary assignments tested. For launches
at 8–22 alone the remote rank through 24 is 44. Later we extend
to write 44, the shortest L2 history. The planned 16–32 control
needs three choices in each history. L2-9093 has only one, so
that test is unavailable. Two independently implemented loop
calculations agree through write 44 to \(1.4\times10^{-9}\)
per component on the recorded assignments. The earliest
dependence of the calculated means is a sensitivity limit.
The observations give no precise first flight time.

## A causal bound in three spatial dimensions

Use the expanding flat slicing in the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
**prop:pair-history-clock**. Assume that the tested choices
are fresh local events, that the compared locations are
comoving, and that the reports have no alternative channel
outside the metric cone. Assume a common calibration of the
origin labels with a constant \(\gamma>0\) expansion times per
write. Normalize the scale factor at opening 1 to one. Measure
initial distances in horizon radii R. From label s through t
any causal path has available comoving length at most
\[
 b(s,t)=\int_s^t\gamma e^{-\gamma u}\,du
       =e^{-\gamma s}-e^{-\gamma t}.
\]
An indirect path or a relay wait cannot enlarge this bound.
Use the opening of the first affected write for the earliest
possible send. Allow both incident home triangles. The
compensating transfer is later and inside the same support.

For the 8–22 panel take only corners at least two corner edges
from **every** selected seam. Through write 44 the true
assignment scores first out of 4,096. At the [matched hand rate](MODULAR_CLOCK.md)
\(\gamma=3.004549\), every launch has \(s\ge7\). Even the
infinite-future budget is at most **\(7.345\times10^{-10}R\)**.
Thus a model putting *every* source and listener pair farther
apart at opening 1 fails this test. The inference is existential
over the panel. It supplies no individual distance. The finite
bound up to each observed t needs the expansion law only
through that t.

### Use the carrier for bearings and leave the depths free

Use both the [round directions](../../archived_laws/unison/round_screen/geometry.py)
and the [rank-three slow band](CARRIER.md), normalized to unit
vectors. Assume either map locates the source within one of
its two projected triangles and the detector along the supplied
corner direction in a common initial chart. No restriction to
motion along the surface is required. At angle \(\beta\) and
nonnegative initial radii r and q, the squared separation is
\[
 d^2=r^2+q^2-2rq\cos\beta
 \ \ge\ \max(r,q)^2\sin^2(\min(\beta,\pi/2)).
\]
For an acute angle complete the square at either endpoint. For
an obtuse one the cross term is nonnegative.

For a whole triangle look for a unit normal perpendicular to
the target whose dot product with each vertex is at least k.
Any positive linear combination, normalized, then has dot
product at least k. Test projected vertices and projected side
normals. Use one where every vertex is on the opposite side
of the sky. The minima over 5,794 triangle and listener pairs
are 0.25114 or more on the round map and 0.24277 or more on the
slow one. We use **0.24**. These are numerical checks with margin.
[Lean](LateSignal.lean) proves the finite implication from
these angular bounds and a causal path. It does not assume
the existence of that path in the code.

At the matched rate at least one communicating pair would have
to start with **both radii below \(3.061\times10^{-9}R\)**.
Even substituting the low endpoint of the L1 hand interval
gives \(5.277\times10^{-8}R\). The latter is a sensitivity check.
The hand reference, lack of winding and identification with
optical modular time are still assumptions. A small cluster near
the centre can evade this comparison. So can reading the
angular modes as nonlocal observables.

### Area and one Planck time per write

As a *different* calibration extend **eq:lambda** of the
spacetime paper to a small sphere. Set the area per home to
\(1.6309682414\,\ell_P^2\), the initial horizon to
\(R=\sqrt{320(1.6309682414)/(4\pi)}\,\ell_P\), and take
one Planck time per active write. Then
\(\gamma=c\,t_P/R=0.155170\), for a growth factor 41.43
over 24 writes. These units and this small-sphere continuation
are supplied. They differ from the matched modular rate.

For a trial lower radius r keep only the distant reports where
\(k_{if} r>b(s_i,t)\) for **every** launch i and detector f,
with zero travel budget before launch. For each candidate pair
use the smaller sine bound over both triangles and maps, less
\(10^{-6}\). The source can be anywhere radially. If all listeners
initially lie at radius r or more, the selected data should
contain no information about the choices.

| Lower radius in R | Selected four-channel reports | Rank out of 4,096 | Tail |
|---|---:|---:|---:|
| 0.25 | 5,694 | 428 | 0.10449 |
| 0.50 | 15,489 | 1 | 0.0002442 |
| 0.75 | 17,177 | 1 | 0.0002442 |

The half-radius test rejects that joint placement even allowing
a correction for the three trials. Omitting L2-6093 gives rank
1 of 512. The quarter-radius test has little sensitivity. The
calculated score spread there is below 0.001 nat. This comparison
says nothing directly about Level 202.

[Bearings and masks](bearing_budget.py) · [Three-dimensional bounds](bearing_budget.json)

## Can one receiver read the choices?

Keep the half-radius mask from all launches and use the finer
words. Each detector sample is one set of four loop quadratures.
A local comparison uses only the corner detector outcomes in
that home. Calibration still requires the shared opening
settings and the altered ledger above. The best shared choice
is ahead of the next candidate by 32.01, 15.07, 11.79 and
79.63 nats respectively. The margin in home 0's
single first place is only about 0.04 nat.

| Settlement | Possible words | Shared rank | Home 0 samples | Home 0 rank | Home 319 samples |
|---|---:|---:|---:|---:|---:|
| L2-6093 | 64 | 1 | 132 | 1 | 17 |
| L2-7093 | 64 | 1 | 44 | 2 | 0 |
| L2-8093 | 64 | 1 | 132 | 28 | 0 |
| L2-9093 | 16 | 1 | 132 | 2 | 0 |

Across these separately initialized histories there are \(2^{22}\)
assignments. The combined ranks are 1 for shared outcomes, 1,524
for home 0 alone and 4,194,304 for 319. The last has no eligible
outcomes on three histories. It gives no exclusion. The combined
test measures dependence across repetitions. It cannot give
one observer access to four universes. Separate service orders,
matrix exponential algorithms and ring traversals agree on
the result. The [local test](local_choices.py) recomputes every
score in both implementations.

[Individual choices and all competitors](local_choices.json)
· [Checks](test_late_signal.py)

## A comparison confined to the surface

Separately assume propagation along the intrinsic polyhedral
surface calibrated at opening 1 by the two-band speed
\(v=0.40053\) small edges per write. On that surface a graph
distance d from the nearer endpoint of a source seam gives
a lower bound \(\sqrt3\,d/2\) from the seam, using the
[altitude argument](CONE.md). Restrict to corners off all
changed seams. Select reports outside every proposed cone
with travel distance \(v b(s,t)/\gamma\), using \(v(t-s)\)
at zero growth. The wider control allows one extra edge of
support and moves emission one write earlier. This test does
not apply to a shortcut through the ball.

| Growth in 24 writes | Point rank of 4,096 | Wider rank of 4,096 |
|---|---:|---:|
| 1 | 4,040 | 3,088 |
| 1.25 | 3,874 | 1,330 |
| 2 | 3,394 | 3,127 |
| 4 | 2 | 165 |
| Matched modular conversion | 1 | 1 |

The fourfold point result survives a ten-test correction. Its
wider version does not. At growth 1, 1.25 and 2 the calculated
spread outside the point cone is below 0.2 nat. Low power leaves
those growth factors unresolved.

[Reach calculation](reach.py) · [Scores](reach.json)

**Scope.** These are retrospective, overlapping comparisons with
plans recorded in [stages](REPLY_PLAN.md). Assignment probabilities
refer to the specified comparisons. They make no correction for
the entire research history. The three-dimensional result requires
a common chart, calibrated times and local causal interpretation of
the instrument supports. If the screen encodes extended bulk
operators, its angular indices need not locate local sources.
A successful alternative must explain the same later information
and predict an independent range or correlation on that reading.
Nothing here derives gravity or particle identities.
