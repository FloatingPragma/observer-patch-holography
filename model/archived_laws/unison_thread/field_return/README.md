# Can 281 read a remote reply from the launch ring?

**1 · 2a · 2b.** On one controlled level 2 opening, receiver 281
can tell both **which way a distant double moved and whether it stayed
away for one extra local write**, using the field reports of six
launch homes in its sealed delivery. The original test restricted to
281's own three corners and three edges failed its threshold twice.
Resolving a controlled delay from 64 later readings leaves the flight
time, bearing, radial depth, particle identity and gravity open.

## What moved and what was read

Use the [Shuttle pilot](../../unison_shuttle/relay/README.md) to choose
one preparation, L2-117093, and run [Thread](../law.py) on all 320 homes.
The pilot supplied the intervention design. The detector samples come
from ten new complete Collider settlements. Each origin's active clock
advances by $\pi/(6\log 3)$ per write. Match labels on the recorded
comparison protocol. Neither receipt order nor a common label gives a
universal time.

* On write 2 the double at 281 and vacancy at 128 cancel. Transfers go
  through 283 and 280 in A or through 130 and 131 in B around corner
  94. The loads then agree. Every edge gain agrees on 3–13. Different
  currents on 2 leave a different loop history.
* At 53, a double faces three singles at the opening of 14. Its
  priority for each is the preceding closing reading minus one half.
  In order 134, 61, 55 the recorded readings at 13 are
  $(-1.19706,-1.23114,0.73675)$ on A and
  $(-1.19929,-1.15247,0.66031)$ on B. Home 55 loses the offer
  comparison to 53. Both other homes beat 53. The order selects
  134 on A, 61 on B. This is the first unequal gain since 2.
  Reversing the offers at 53–134 on 14 sends the A double to 61
  (AX) and leaves B unchanged (BX). This control separates the
  response to the moved double from a response to the swap alone.
* On 15 it returns to 53, or on 16 in the W preparation. Every other
  gain on 15–78 is zero. The [audit](audit.py) checks each transaction
  from both endpoints, including the ranks that differ on 15–16, the
  priority at 53, equal loads after return and the Thread hand trigger.
  The local 53 interval from departure to return is either one or two
  active increments. No detector is handed the realized return label.
* The launch aperture in 281's delivery uses the union of reports
  from 128, 131, 130, 281, 283, 280. Seven distinct corners supply
  four real loop components each and twelve edges supply one average
  of the two opening reports each. Shared readings count once.
  The 64 labels 15–78 give 2,560 entries, including 960 at 281 alone.
  The four complete receivers 0, 319, 281 and 53 agree on every
  delivered active entry within each settlement. They share the
  measurements and do not supply four independent confirmations.

## Two tests, in order

The [first plan](PLAN.md) specified 281 alone. The [second plan](WAIT_PLAN.md)
widened the aperture after that failure. Each fresh arm uses independent
loop and opening-average errors after 2, with the same underlying
opening, closing errors and offer contrasts up to the specified swaps.
These are repeated measurements of one apparatus. Both plans and the
pilot manifest are pinned in [run.py](run.py).

| Reading | Expected distance from midpoint | First score | Second score | B minus BX control | Result |
|---|---:|---:|---:|---:|---|
| [281 alone](result.json), 134 vs 61 | 4.287 | +3.400 | −4.419 | +0.861 | Miss |
| [Fresh 281 alone](wait.json), 134 vs 61 | 4.287 | +4.884 | −3.815 | −0.663 | Miss |
| Fresh launch ring, 134 vs 61 | 6.451 | +7.952 | −6.113 | −1.353 | Pass |
| Fresh launch ring, 15 vs 16 at 134 | 5.890 | +6.273 | −6.834 | | Pass |
| Fresh launch ring, 15 vs 16 at 61 | 6.403 | +7.033 | −5.940 | | Pass |

The conditional forecasts use the supplied screen and interaction,
measured first opening contrasts, and recorded edge gains through 14
except the two exits at 14. [read.py](read.py) masks both before
decoding. The four possible continuations add one departure and its
equal opposite at the specified delay under the controlled hold.
No seed, hand, close at 13, fork choice, post-14 transaction or hidden
link enters the prediction. The [blind test](test_return.py) deletes
both home copies of both fork contacts and the entire suffix from the
source records and recovers identical forecast inputs. Spectral and
Taylor predictions agree within $4.45\,10^{-8}$ over the target
coordinates. The forecasts are conditional calculations. The actual
observations come separately from the sealed deliveries.

For measured vector $y$ and candidate means $a,b$ score

$$Z=\frac{(y-(a+b)/2)\cdot(a-b)}{\sqrt{3}\,\|a-b\|}.$$

The opening average error is independent of the offer contrast.
The loop report errors never determine gains. Both have variance
three with independent draws in this instrument. With the controlled
gains fixed, the score has unit error and expectation
$\pm\|a-b\|/(2\sqrt{3})$. The two scores must individually exceed
five in the correct directions. The control projects B minus BX
on the same unit vector with noise scale $\sqrt{6}$ and must have
magnitude below five. Scores measure separation from a conditional
midpoint. Absolute residual checks accompany both reports, including
an upper tail of 0.0195 for AXW2. The tests share readings.

A [retrospective comparison](audit.json) also hides which of the four
A responses occurred. Choosing the nearest of all four predicted
vectors recovers each of the four settings. The smallest of twelve
signed margins is 5.282. The smallest predicted half-gap is 5.890,
giving a conditional error bound $3\Phi(-5.890)$, about
$5.8\,10^{-9}$ per reading by the union bound under the stipulated
Gaussian instrument and four exact means. This reuses the same
observations and does not quantify model error or prevalence.

## What the earliest changes establish

Thread uses [Shuttle's field update](../../unison_shuttle/law.py).
The [support argument](../../unison_shuttle/beacon/Support.lean)
applies to a fixed pair of gain histories, including nonlinear
updates. Replace the gain history one differing edge at a time.
Each intermediate calculation shares the other gains. Equality
before the earliest allowed change therefore composes over these
replacements. The intermediate histories need only define field
calculations. Only the two endpoints are used as experimental arms.

For a source edge changing from label $t$ onward and disjoint
detector edges at minimum corner distance $d$, a target loop cannot
change before $t+d+1$. Its neighbouring target opening cannot change
before $t+d+2$, by the off-edge bound. The closing report uses the
electric update before the next opening and can change at $t+d+1$.
Take the minimum over the source edges. These bounds concern the
specified gains, with equal measurement errors in a paired close.
They give no unconditional speed limit for rerouted transfers.

| Matched closing reports | Source write | Corner distance | Earliest permitted and first different | Largest absolute difference there |
|---|---:|---:|---:|---:|
| A vs B at 53 | 2 | 1 | 4 | 0.01660 |
| A vs AX at launch ring | 14 | 1 | 16 | 0.01490 |
| A vs AX at 281 | 14 | 2 | 17 | 0.000764 |

The [audit](audit.json) uses $10^{-12}$ to flag numerical differences.
B and BX closes agree throughout 78. Matching noise across settlements
is a calibration unavailable in a single history. The independent
outgoing detector at 53 on 3–14 has only 0.302 expected midpoint
distance. At 281 on 17 the two reply forecasts differ by only 0.00180
in midpoint units. Even with the wider aperture the extra wait
gives less than 0.010 at its first possible loop difference on 17.
The eventual discrimination uses the accumulated response. A
finite screen with persistent link memory explains the result.
A three-dimensional range measurement would need an independent
travel-time calibration and a test against that screen account.

## Preparation, archive and replay

[run.py](run.py) reorders the two random offers before the winner
is read, using the pilot's target loads and the plans. This strongly
conditions the experiment on a rare sequence of legal offer rankings.
The order prescription sets 55 of 480 signs on an ordinary hold
and 59 at release or during a one-write wait. That fixes 3,524
or 3,528 binary choices over the 64 writes. Under unconditioned
independent fair offers the chance of those particular prescribed
ranks is $2^{-3524}$ or $2^{-3528}$ given that many draws. Other
ranks can produce the same motions. This supplies no prevalence
estimate for the phenomenon.

A finite check of the hold uses only the two possible load vectors
and the recorded offer signs. For a single pair with loads $a,b$ and
first side winning indicator $u$, its gain is
$\lfloor(a+b)/2\rfloor+u((a+b)\bmod 2)-a$. Before release this
vanishes on every edge. On release it vanishes except on the return
edge, where the lower-indexed home 53 gains one. After that contact
the returned vector gives zero for all remaining edges, including
the rest of that write. Induction over contacts therefore forces
this continuation for any ordering of these pairs once each per
write. [forced_motion](audit.py) tests all 480 individual cases in
each reachable phase without using the actual gains. This certificate
only covers the controlled interval.

All gain decisions,
field evolution, hand reads, consent and delivery execute throughout.
Unrestricted offers resume on 79. All ten settlements have 43 strict
repairs and end after 133–153 active writes. The full manifests record
each receiver's local seal and the hashes of all original files.

The forward process uses Collider commit
`1510d6f5e11f963990f80451bf813f30eab4ccac` and the Thread
active read condition. A separate legal-order replay must match
every array. [packet.py](packet.py) checks the four deliveries
before reducing them for distribution. [First extracts](packet/)
contain all meters through 78. [Fresh extracts](fresh/) retain
the aperture, first contrasts, three priority readings and offer
signs. Both retain active comparison words, appointments and hand
reports. The originals can be regenerated from the two manifests
using NumPy 2.3.5 and the sibling Collider checkout. A second run
reproduced both sets of extracts byte for byte locally.

From the repository root with the project Python environment active

```sh
d=model/candidate_laws/unison_thread/field_return
p=model.candidate_laws.unison_thread.field_return
work=$(mktemp -d)
python -m "$p.run" ../large-defect-collider "$work/trial"
python -m "$p.packet" "$work/trial" "$work/packet"
python -m "$p.run" ../large-defect-collider "$work/repeat" --fresh
python -m "$p.packet" "$work/repeat" "$work/fresh" --fresh
diff -qr "$work/packet" "$d/packet"
diff -qr "$work/fresh" "$d/fresh"
python -m "$p.read" > "$work/result.json"
python -m "$p.wait" > "$work/wait.json"
python -m "$p.audit" > "$work/audit.json"
python -m pytest -q "$d"
```
