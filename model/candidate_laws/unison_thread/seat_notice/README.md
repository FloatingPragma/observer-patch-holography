# What can a sender tell from its next contact?

**Home 0 can tell that another contact changed its neighbor's load.**
On ordinary L3-1963001, 0 passes a vacancy to 256 on write 8 and sees a
single there on 9. At seal the report from 256 shows the change at its
contact with 192 on 9. On L3-1973001, 0 sees the same pattern with 64
on writes 2 and 3. This time the change occurred on 2, with 128.
The second case defeats an inference about the order on 3.

[Plan](PLAN.md) · [Local reader](read.py) · [Results including misses](result.json)
· [Additional checks](checks.json) · [Reproduction](#reproduction)

## 2a · A local reading and a withheld comparison

The sender A starts a write t with a vacancy (q = −1) or a double
(q = +1). Through the first transfer out it meets only singles. Call
the recipient B. Keep the launch if the prior closing meter oriented
from A to B satisfies $q C_{AB}(t-1) < 1/2$. At the next meeting A's
own word reports B's incoming load. **Absence** means this differs
from $1+q$. A transfer back requires B to present $1+q$ and A to
change from single to $1+q$.

The withheld question is whether either of B's two other signed
closing readings $q C_{Bj}(t)$ exceeds $x=q C_{BA}(t)$. A knows x
by reversing its own seam reading. A predicts yes on absence, no
otherwise. This infers a prior comparison from a later reading.
Only the check uses the two other meters. It is possible to make the
local call from one sender's records without a seed, a fitted history,
another sender's data or a second settlement.

| Ordinary L3 | Launches | Actual transfers back | True yes | False yes | Missed yes | True no | Errors by absence / x < 0 / always yes / always no |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1963001 | 1,227 | 382 | 416 | 14 | 276 | 521 | 290 / 346 / 535 / 692 |
| 1973001 | 1,353 | 427 | 421 | 23 | 319 | 590 | 342 / 366 / 613 / 740 |
| 1963001 certified | 326 | 121 | 108 | 0 | 75 | 143 | 75 / 92 / 143 / 183 |
| 1973001 certified | 342 | 115 | 104 | 0 | 72 | 166 | 72 / 84 / 166 / 176 |

The certified rows are subsets. Contacts can overlap, so these counts
carry no independent-trials significance claim. Home 0's only eligible
launch on each history lacks certification. Its first prediction succeeds,
its second fails. At 64 the two signed rival readings are −2.472 and
−2.135 against +0.266. Both fall below the local threshold despite absence.

The planned retrospective examples take the lowest home index among
those with the most certifications per sphere. On 1963001 home 124 gets
one of three certified comparisons right. It sends + to 127 on 40 and
sees a single on 41. The two signed competitors −0.416 and +0.649 both
beat −1.439. It misses positive answers on 13 and 28. Home 367 gets
four of four on 1973001, all negatives. Constant guesses suffice for
each of these small individual sets.

## 2b · When absence proves a higher meter

The certificate uses comparisons available at seal. A alone generally
cannot apply it. The [order rule](../../unison_shuttle/law.py) fixes
all contact slots for t from the previous loads, closings and ballots.
[Delivery](../../unison_shuttle/records.py) verifies that order. Use its
recorded slots for reachability, without reading t's outcomes.

1. Require B and its two neighbors other than A to begin t single.
   The priorities at B are then zero for those two contacts and
   $q C_{AB}(t-1)-1/2 < 0$ for AB. The launch is B's last contact.
2. Mark each initial nonsingle by its origin. At each scheduled
   meeting replace both possible-origin sets by their union. Require
   that all three neighbors of B at close have no possible origin
   except A. This is conservative because a pair of singles always
   stays single. A's own deviation stayed at A until its launch and
   ended at B, which had no further contact. Thus at close B holds
   $1+q$ and all three neighbors are single. The [tests](test_notice.py)
   independently walk the recorded slots backwards to check the mask.
3. At B on the next write all priorities are $q C_{Bj}(t)-1/2$.
   With distinct ranks against A, if neither competitor beats x,
   B meets A first and necessarily presents $1+q$. Absence therefore
   proves a higher meter. Another contact may leave that load
   unchanged, so presentation alone proves no converse.

No ties occurred. The 14 and 23 false positives without certification
show the cost of assuming this condition from A's launch alone.

## Additional checks after the planned comparison

**Hidden change.** Drop the closing threshold. Between A's two
contacts the difference between B's next incoming and previous outgoing
loads equals the sum of B's changes at other contacts. Each changes its
load by at most one. On 3,531 and 3,821 departures A alone detects at
least one change 2,159 and 2,226 times respectively, including 14 and 3
where at least two are required. At seal 217 and 265 further cases show
changes that cancel. This inference holds even in home 0's false positive.

**A real reversal.** On the ordinary [00 record](../seat_clock/SIGNAL.md)
of 1973001, 543's last word on 21 is 12, giving its vacancy to 540.
Its first on 22 is 28, taking it back. At seal 540 has the reverse
words 28 and 12 with no intervening load contact. The local guess of
no higher meter succeeds here without the conservative certificate.
Across all departures before the threshold, A records 109 and 108
transfers back with consecutive local contacts. Only 85 and 84 of
those are consecutive at B too. The return word cannot settle that
distinction by itself.

**Stronger baseline.** Fitting the best cut $x<c$ to every answer on
each sphere gives 240 and 295 errors, beating absence alone. Guessing
yes on either absence or $x<0$ gives 190 and 220 errors. On certified
cases the respective counts are 62 and 60 versus 47 and 43. This
combined rule is exploratory. It needs a fresh test and comparison
with richer local predictors.

These comparisons concern successive active writes, one reference
interval $\pi/(6\ln 3)$ apart at A. The within-write contacts have no
separate clock calibration. This passive detector gives no selectable
message, independently calibrated round-trip distance, lasting particle
identity, dimensionality or gravitational response.

## Reproduction

From the repository root, with NumPy 2.3.5 for native replay, run

```sh
python -m model.candidate_laws.unison_thread.seat_notice.receipt
python -m model.candidate_laws.unison_thread.seat_notice.read
python -m model.candidate_laws.unison_thread.seat_notice.check
python -m pytest -q model/candidate_laws/unison_thread/seat_notice
```

[Replay](receipt.py) executes the unchanged Thread law from initialization
through settlement under late service. It verifies the complete
[1963001](../seat_wave/larger_receipt.json) and
[1973001](../seat_wave/stay_receipt.json) receipts, including 125 and 652
active writes and seals at 0 and 1279 of 173/169 and 700/696. It matches
home 0's delivered prefix against [seat_clock](../seat_clock/clock.py)
through writes 65 and 63. The last prefix write supplies replies only.
No hand extrapolation enters this test. The ordinary 00 packet is a
cross-check of the same history and supplies no extra trials.

The compact files contain one row per departure in write and sender
order. Columns give the previous AB closing, current AB closing and
the two current outward closings at B in neighbor order excluding A.
Only the previous closing is retained for departures outside the
threshold. Other columns in those rows are zero padding. Replay checks
the saved arrays exactly. Tests use the hashed extracts.
