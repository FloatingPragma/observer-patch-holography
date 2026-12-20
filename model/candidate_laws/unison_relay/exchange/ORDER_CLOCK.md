# Does the remote source change the waiting hand at 14?

**1 · 2a.** The source changes the order of the pulses that 14 records
while its load stays fixed. The first sign of the released hand favors
the recorded order by **2.566 log units** on one signed run per trial.
That falls short of the comparison level $\log 100=4.605$. An exploratory
comparison using two runs with a common detector stream reaches 7.852.
Its extra sensitivity depends on that external coupling.

**2b.** The registered free turn per active write stays fixed throughout.
The source changes which operations intervene between turns. This does
not measure a change of clock rate, distance or gravitational redshift.

[Original remote experiment](REMOTE_PLAN.md) · [Sealed deliveries](remote.npz)
· [Receipts](remote_receipts.json) · [Reader](order_clock.py)
· [Results by trial](order_clock.json) · [Tests](test_order_clock.py)

## Which records enter?

This is a retrospective study of all 128 L0 triplets. The original
[experiment](remote.py) ran each source setting $s=-1,0,+1$ to consent
with both service orders and all twenty receivers. The first current
on 1–2 identifies $s$. Home 14 shares no corner with either source
home. Its opening load is $1-q$, with $q=\pm1$. Controlled offers keep
14 at this load through write 25. The origin clock counts
$\pi/(6\log 3)$ per active write.

The reader uses the recorded partner labels, contact words and offer
contrasts. At 14 apply the free turn at each write and then the three
port pulses in order. For the rival change **only the order of those
pulses while held**. The first appointment is fixed by the opening
ballots. For writes 2–25 let $c$ be 14's previous three closing
readings oriented outward. All three neighbors are single and the
relevant prior signs vanish. The [priority rule](../../unison_reply/law.py)
therefore visits in increasing order of $qc$. The rival sorts by
$q(c-s\mu)$, with $\mu$ the previous outward closing shift predicted
by the [unit-source forecast](remote_score.py) and zero at close 1.
It preserves the recorded errors, contrasts and 25 free turns.
This comparison tests a response model on the archived histories.
There was no additional repair run.

As a separate check, every adjusted order matched the corresponding
neutral run. The three held contrasts differ by at most
$1.8\times10^{-15}$ between matched runs on any write. The rival
uses the known source setting and calibrated shift. The paired neutral
record is unnecessary for its prediction.

On release at write 26 follow the hand in both forecasts through
the same measured appointments. Include every pulse, link transport
and exchange on nonzero gain. Calculate the links from earlier recorded
contrasts and currents with the registered field update. Use the first
active read of that hand, identified by a changed load ending in a
single. Stop before reset. This can be a different detector from 14.
For detector $j$ and calculated incident amplitudes $v$, the predicted
plus probability is $|v_0+\eta_j v_3|^2/2$ with $\eta_j=1$ at even
homes and $-i$ at odd ones.

No later sign, private simulator field, seed or detector draw enters
that calculation. Other detectors can affect later appointments.
Read the score as a forecast conditional on the prefix before the
sign. A missing read contributes zero log advantage. All 384 first
reads happened at consent. No selection by survival, path, sign or
detectability was applied.

## One signed run per trial

Use the same polarity choices as the [remote sign test](remote_score.json).
The choice identifies the arm to score. The target here is the eventual
detector sign. Sum natural logs of the probability of the recorded
sign under the actual order divided by its probability under the rival.

| Runs | Read / total | Runs with reordering | Writes reordered | Recorded wins / rival wins / ties | Log ratio |
|---|---:|---:|---:|---:|---:|
| Selected polarity | 128/128 | 82 | 126 | 48 / 34 / 46 | 2.566 |
| Opposite polarity | 128/128 | 82 | 133 | 46 / 36 / 46 | 2.557 |
| Neutral | 128/128 | 0 | 0 | 0 / 0 / 128 | 0 |

On the selected runs the two plus forecasts differ by 0.0437 on
average in absolute value, counting all trials. Thresholding at one
half gives 103 correct signs for the recorded order, 104 for the rival.
These are noisy binary observations. The two signed panels share
random inputs. Adding their log ratios as independent evidence would
overstate the result.

## What does the matched comparison add?

Across the two signed settings the held orders differ on 111/128
trials and the signs on 37/128. Five sign changes occur with **identical
held orders**. For example, on trial 60 both detectors read at home 6
on write 27. Even with the same order at 14, the plus forecasts differ
by 0.2002. The source can also change subsequent transport. Of 128
pairs, 69 reach the same detector at the same write, 63 of those also
match all timed swaps, and 59 of those use the same detector draw
index. Fourteen of the latter signs differ. Matching swaps does not
equate the transport matrices.

An additional **exploratory** score uses the known experimental
coupling after inspecting the matched readings. For each signed pair,
order the detector draws by active write and then increasing home
number, as in [the detector](../../unison_weave/law.py). Take the
first stream index at which either arm reads the hand from 14. The
mask and identity of that hand are known before the corresponding
draw. A stream index is a feature of the paired experiment and has
no interpretation as a shared physical time.

* In 68 pairs the indices differ. Score only the earlier read,
  giving −0.134 log units in total.
* In 60 pairs both read at the same index. Both use the same uniform
  under the [input protocol](remote.py). For a plus sign take the
  interval $[0,p)$ and for a minus take $[p,1]$. The joint probability
  is the length of the intersection. This gives 7.986 log units.
  No uniform value is needed.

All 128 pairs enter once. The total 7.852 depends almost entirely on
the shared draws. Trial 109 contributes the most. Home 4 recorded
plus for the negative source and minus for the positive source on
write 31. The two thresholds differ in that direction by 0.08003
under the recorded order and 0.00521 under the rival. Omitting this
pair leaves 5.121 log units. This post hoc check cannot substitute
for the single-arm comparison or establish what an observer can
resolve from one run. An independent repeat would need to fix the
pairing rule before scoring.

## Replay

From the repository root, using the existing environment and saved
deliveries, run

~~~sh
python -B -m model.candidate_laws.unison_relay.exchange.order_clock
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/exchange/test_order_clock.py
~~~

Each JSON case records the hold-order change count, first read's
one-based write and home, zero-based detector draw index, number of
swaps, both plus forecasts in recorded/rival order and the actual sign.
The tests check all detector indices. On six triplets they also compare
the full-hand forecast and an independent spectral-link calculation
using the matching neutral order as the rival.
