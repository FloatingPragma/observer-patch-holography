# Can the two homes at station B resolve a change of one tick?

**The 32 new readings leave both proposed clocks open.** At homes
1033 and 1038 the ordinary free turn earned a likelihood ratio of
3.39 against the [fixed retiming](RETIME.md) and 1.04 against the
[steady slowdown](RATE.md). The [plan](STATION_PLAN.md) required
1,000 in either direction. The retiming preserved every sign
probability on the earlier ordinary history. On these new
preparations it changes the predicted plus probability by an
average of 11.86 percentage points in absolute value.

[All predictions and signs](station.json) · [Receipts](station_view/manifest.json)
· [Preparation](station_run.py) · [Reader](station.py)
· [Independent checks](test_station.py)

## 1 · How each observer kept the same hand

Station B in the [travel comparison](TETRA.md) is seam 328. Its two
ends are the detectors tested here. The earlier [transfer check](RETIME.md)
found no eligible final sign at either address on the three Compass
histories. We therefore prepared one detector on each of 32 full
L3 [Thread](../law.py) spheres, with seeds 1753001 through 1753032.
Each detector started eight times with a vacancy and eight times
with a double. Every start enters the score.

| Detector | Reserve → middle → detector | Read at 162 | Read at 163 |
|---|---|---|---|
| 1033 | 1026 → 1038 → 1033 | 10 | 6 |
| 1038 | 1035 → 1033 → 1038 | 8 | 8 |

The reserve starts with the opposite deviation. All other homes
start single. Ordering the two offers on selected seams holds
both deviations through write 161. It preserves each unordered
pair, including its mean and contrast magnitude. Thread sets the
appointment order. On 162 the reserve passes its deviation to
the middle home. The middle home keeps it against singles. Its
meeting with the detector cancels both deviations on 162 or 163,
depending on when that contact occurs.

The reader checks both copies of every contact on the three homes.
At the detector no moving odd split ever exchanges the hand. The
only change is the final even split into two singles. At that
close Thread reads the original hand for the first time. Each of
the 32 histories ends active repair there, with one strict repair
and 5,198 active writes summed across preparations.

## 2a · What the detector can predict

Each active write advances the local modular reference by
$\pi/(6\log 3)$. The comparison assumes that a change in elapsed
time multiplies the [free turn](../../unison_spindle/law.py).
Keep the recorded pulses, appointments, detector basis and read
trigger fixed. The three prescriptions for that turn are

* the ordinary multiplier 1 throughout,
* the [frozen profile](retime.json) on writes 131 through 161,
  ordinary elsewhere, with one tick less in total,
* a multiplier of $170/171$ from write 18 through the read,
  ordinary before 18.

The third comparison accumulates a deficit of $145/171$ or
$146/171$ tick by the read. The [earlier sensitivity calculation](RATE.md)
extends that slowdown through 188 on a different history.

Start from the registered hand preparation. At each write apply
the free turn, then the three pulses in the detector's own order.
Each angle is the opening difference divided by $\sqrt{12}$,
with sign reversed at the higher address. The detector's own
partners and opening pairs suffice. Project onto its registered
analyser to predict the plus probability. For example, on 1753001
home 1033 reads plus at 163. Its probabilities in the three models
are 0.4010, 0.1059 and 0.1379.

### Likelihood and resolution

The table gives natural log likelihood ratios of the ordinary
turn over each alternative. Positive values favour the ordinary
turn. The address and load rows regroup the same 32 signs.
Only the combined comparison sets the decision.

| Signs used | Plus signs | Fixed profile | Steady slowdown |
|---|---|---|---|
| All | 7 of 32 | 1.221 | 0.042 |
| 1033 | 5 of 16 | 1.526 | 0.521 |
| 1038 | 2 of 16 | −0.306 | −0.478 |
| Vacancy | 3 of 16 | 1.337 | 0.645 |
| Double | 4 of 16 | −0.116 | −0.602 |

The expected plus counts are 7.757, 7.278 and 7.344 in the order
above. Which preparations returned plus matters. Relative to the
ordinary prediction, the mean absolute changes in plus probability
are 0.1186 and 0.1037.

The [certificate](RETIME.md) bounds the sum of absolute errors
in the trial profile by $10^{-7}$. The derivative of a binary
probability with respect to one multiplier has magnitude at most
$2(\pi/6)(3+\sqrt5)/2 < 3$. Allow $3\times10^{-7}$ on each
profile probability for that uncertainty and $10^{-8}$ numerical
padding on each probability in every model. Taking the adverse
endpoint for each observed sign gives the following outward bounds.

| Alternative | Combined log ratio | Best equal-prior success |
|---|---|---|
| Fixed profile | [1.22061, 1.22068] | 86.507% |
| Steady slowdown | [0.04249, 0.04250] | 82.744% |

Success here means the chance of choosing the correct model
with equal prior odds, conditional on these measured settings
and independent sign draws. For product probabilities $P,Q$
the reader sums $\tfrac12\sum_y\max(P(y),Q(y))$ over binary
strings by sorting the likelihood ratios of one half and finding
the cutoff for each other half. The tests check all $2^{16}$
outcomes directly within each subgroup. The table evaluates the
central predictions. Under the same probability allowances the
absolute changes in success are at most $5.12\times10^{-6}$ and
$3.2\times10^{-7}$ respectively, by summing the per-sign errors
in both models and dividing by two. These success rates use a
decision threshold of equal likelihood. The planned evidence
threshold is much higher, at $|\log L|\ge\log(1000)$.

## 2b · What the receivers agree on

Receivers 0, 1279 and the detector verified the same active
record on each sphere. For a final active write $n$, receiver 0
sealed at $n+48$, receiver 1279 at $n+44$, and the detector at
$n+44$ for 1033 or $n+45$ for 1038. The active sign precedes
these seals. Each receiver can check that sphere's prediction.
Pooling the 32 trials is an external comparison.

The clock profiles are supplied alternatives for the same
instrument. The experiment leaves open a clock fitted separately
to each preparation, the conversion between free turns and
physical flight time, and drift at another station. The
[relative drift test](DRIFT.md) compares B and D together on
one delivery per preparation.

## Replay

From the repository root use the [Thread environment](../REPLAY.md),
including python-flint for the profile certificate. Compact replay
uses the saved three-home windows, the [earlier opening
pairs](RATE.md) and the original [active records](../clock_past/fresh/view/manifest.json).

~~~sh
set -e
d=model/candidate_laws/unison_thread/signal_clock
p=model.candidate_laws.unison_thread.signal_clock
python -m "$p.station" | cmp - "$d/station.json"
python -m pytest -q "$d/test_station.py"
~~~

For full regeneration use Node and the sibling Collider checkout
with the revision pinned in the [manifest](station_view/manifest.json).
The runner checks the kernel digest, settles through consent,
compares the full output to a second legal execution in late
order, and verifies the three deliveries. It saves the contact
windows, seals and complete history digests. The windows cover
every active write at the three named homes. Verifying the
remaining homes requires the full executions.

~~~sh
w=$(mktemp -d)
python -m "$p.station_run" ../large-defect-collider "$w/station"
diff -qr "$w/station" "$d/station_view"
~~~

The [tests](test_station.py) independently rebuild the geometry,
pulse matrices, raw offer magnitudes and recorded sign draws.
Seeds enter the generation and the draw audit. The sign forecast
uses the detector's recorded openings and the stated calibration.
