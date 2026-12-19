# What reaches the outside if the path stays open?

**Both outside receivers together can detect a launch.** On
175 of 176 settled L2 spheres and all four L3 spheres the two
outgoing loads carry information about which side received
the first transfer. They give no evidence here for the extra
preference inferred by counting only paths that stay put.
In two L3 settlements the exterior loads alone challenge
applying those conditional odds before observing any holds.

[Plan](PLAN.md) · [Reader](read.py) · [Measurements](read.json) ·
[Proof and tests](METHOD.md) · [Mean bounds](means.json)

## 1 · A single comparison in two experiments

Take [L2-826093](../conditional_entropy/sample/spindle/records/L2-826093).
Homes 0 and 319 agree on the delivered reports. At write 2 homes
118 and 124 meet first. A double enters at 118. The other inputs
on 118's side are a single at 119 and a double at 69. On 124's
side they are singles at 127 and 113. These four inputs are
unaffected by this first decision. At their contacts with 118
and 124, receivers 69 and 113 respectively report a double and
a single on departure.

**Which side got the double at the first meeting?** Keep the
inputs fixed and disclose more of this very same record.

| Available answers | Probability that 118 got the double |
|---|---:|
| Outside inputs only | 1/2 |
| Also the two outgoing answers at 69 and 113 | 2/3 |
| Also that all four outside contacts left their loads unchanged | 4/5 |
| Also the first transaction itself | 1 |

The two outgoing answers occur for 12 of 16 possible outside
sign assignments if 118 got the double, and 6 of 16 if 124 did.
Requiring four holds leaves 8 and 2 respectively. These are
counts of possibilities. The single measured history is the
[earlier four-hold example](../reunion_stock/MOTION.md#why-the-location-odds-change).
The change from one half to four fifths follows from which
reports have been disclosed.

## 2a · Let all four contacts run

Use the same [complete unpulsed deliveries](../outside_survey/REPLAY.md)
from the unchanged Spindle law. At L2 the receivers are 0 and
319, at L3 they are 0 and 1279. The two launching homes each
have two later appointments in that active write. The final
partner on each side reports its own outgoing load. Retain
transfers, holds, cancellations and the final active write.
No requirement refers to a later return.

The law predicts a signed response of **one quarter** in
load units. That is how much of the first choice the difference
of the two outside readings retains on average after subtracting
the effect of their arriving loads. The two answers can be
compared once their reports have been delivered.

| Settlement | Launches | Signed response | Bounds for a common mean | Log evidence for transmission |
|---|---:|---:|---:|---:|
| L2 pooled | 52,464 | 0.2493 | 0.2365 to 0.2623 | 8,018.69 |
| L3 pooled | 8,910 | 0.2478 | 0.2208 to 0.2755 | 1,372.84 |
| L3-1804 | 2,980 | 0.2547 | 0.2097 to 0.3019 | 471.87 |
| L3-2804 | 1,432 | 0.2315 | 0.1578 to 0.3074 | 204.46 |
| L3-3804 | 2,292 | 0.2480 | 0.1952 to 0.3031 | 353.91 |
| L3-41004 | 2,206 | 0.2488 | 0.1945 to 0.3052 | 342.60 |

The last column tests independence of the two readings from
a fair launch given the outside inputs. The exploratory log
threshold is 14.06. Only L2-461093 falls short, at 12.75 on
105 launches. Neither reversing the launch nor substituting
the partners' earlier loads clears the threshold on any history.
The separate mean test alone detects a positive response on
50 L2 and all four L3 histories. The bounds use [bounded
observations and a sequential conditional mean](METHOD.md#bounds-on-the-mean).
The pools are cross-settlement checks.

## 2b · Does a larger count predict attraction?

Hide the launch answer. Use the comparisons in which each
outside partner enters with a single or the same discrepancy
type as the launch. Orient the two sides toward the one
with more such discrepancies. The earlier conditional odds
would favour that side by four to one for a gap of one, or
sixteen to one for a gap of two. Applying those odds before
requiring any hold predicts a mean preference of **at least
0.15** in the outside contrast. Fair allocation predicts zero.

| Settlement | Unequal counts | Preference | Log evidence for fair over those odds |
|---|---:|---:|---:|
| L2 pooled | 6,242 | 0.0072 | 343.06 |
| L3 pooled | 746 | −0.0489 | 57.97 |
| L3-1804 | 272 | −0.0267 | 17.32 |
| L3-2804 | 132 | −0.0170 | 4.27 |
| L3-3804 | 179 | −0.0978 | 23.28 |
| L3-41004 | 163 | −0.0583 | 13.11 |

The comparison in the last column assumes the measured downstream
instrument. No single L2 history clears its threshold. Reversing
the proposed preference gives pooled scores of 225.68 and 12.20
respectively. The weaker test of a conditional mean of at least
0.15 fails to resolve the comparison on any individual sphere.
Its upper bounds in the two pools are 0.0500 and 0.0915 rounded
outwards. The second gap alone has only 207 and 23 cases.

**Scope for gravity.** The mean response of this instrument is
fixed by averaging along the contacts. A source changing the
other inputs can change the raw answers. At fixed schedule and
input calibration the source cannot change the linear transmission
coefficient within one active write. The test leaves open the
stopping time, other instruments, the conversion of contact
separations into distances and the observer's physical clock.
The experiment establishes a transmitted reading and excludes
one account of a pull. It supplies no physical focusing,
expanding volume or Einstein response.
