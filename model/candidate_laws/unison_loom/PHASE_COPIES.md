# What did the same listener hear twice?

**The order of journal imports is too narrow to describe
all the recorded effects.** The next detector reports carry
information about fresh repair choices. This includes choices
on seams with an earlier odd split at least 13 writes ago.
The readings before the possible response give no such result.

The [three-direction proof](DIMENSION.md) remains a result
about representing the selected order of commitments. A
light cone with only those parent paths would miss effects
on other measured records. Treating each import lag as the
first arrival time of a physical signal is unsafe here.

[Plan and follow-ups](PHASE_STEP_PLAN.md) · [Input receipts](manifest.json)
· [Which clocks fit?](PHASE_STEP.md) · [Distance bounds](PHASE_RADIUS.md)
· [Finite implications in Lean](PhaseCopies.lean) · [Checks](test_phase_copies.py)

## Two visits at home 24

On L2-6093, homes 148 and 312 compare their loads on seam
8. Home 24 holds the reading at corner 1. It can compare
the following two reports when the settlement is delivered.
Each pair of numbers is the real and imaginary part of one
trace. The opening choice on the source seam and the next
loop reading have separate addresses.

| Offer at | Gain of 148 | Home 24 at | Triplet reading | Doublet reading |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0 | 9 | (0.969, 0.007) | (2.092, 2.173) |
| 160 | 0 | 161 | (0.501, 1.040) | (3.291, 0.346) |

A hold is informative. In the legal replay reversing the
winner at the first visit changes the circulation by −4.
At the second it changes it by −1. These include subsequent
appointments within the same local write. We never observed
both alternatives at a single appointment.

Run `python -B -m model.candidate_laws.unison_loom.phase_view loom-detectors.html`
from the repository root and open the file offline.
The [reader](phase_view.py) checks the two reversals, shows
the actual readings for all 289 groups and lets the reader
change the proposed minimum radius and clock.

## 1 · Which choices are free?

Keep the [Loom law](law.py) and the eight existing fully
settled histories. Homes 0 and 79 or 319 compare the two
deliveries. The [inputs](phase_records.py) are local
opening comparisons, transfer amounts, closing electric
readings and the four loop channels. One write at a home
has three ordered appointments. Each copy of the same
corner reading has the same payload. Count this only once.

From write 2 on, the fresh signs of the opening differences
are independent fair choices under the specified meter.
They are independent of the opening averages. The first
write also prepares the links and stays out of this
allocation test. Keep the starting loads and repeat the
visit list with the 127 comparison words and the actual
one. Use an alternative word only if a vacancy and a
double remain, so the following write exists. A new load
assignment can alter later appointments. Recalculate them
all. No full substitute sphere, unobserved link trajectory,
private random seed or simulated trace enters the score.

### A stronger control for the stopping decision

For each starting home trace every possible destination of
a load during this pass by taking the union at both ends
of every contact in appointment order. Retain a write if
some vacancy has no possible destination in common with
any double, and some double satisfies the converse.

To see why this works, change all initial loads except
that vacancy to singles. Whatever the comparisons, one
vacancy survives at a reachable destination by conservation.
Restoring the other vacancies can only decrease loads
because each output is monotone in the sum at fixed choice.
Restoring doubles cannot affect the selected destination.
The symmetric argument protects a double. All words now
admit the next report. The [second implementation](test_phase_copies.py)
checks the cones and selected changes using the other
legal ordering of disjoint appointments.

## 2a · Test the response without predicting a link

For an edge e, \(J_e\) is the gain at its lower numbered
home. Let C traverse each ring in detector order.
At write t take the prior electric circulation P from
the average of the preceding closing and this opening
average, oriented by \(C^\top\). Use zero at preparation.
Write A and B for the complex triplet and doublet readings.
Form the following weights at each corner

\[
 W_t=\frac23\Im(A_{t+1}\overline{A_t}e^{-iP/9})
           -\Im(B_{t+1}\overline{B_t}e^{iP/6}).
\]

The signs and factors are suggested by the two
[response rotations](SHUTTER.md#2a--what-the-loops-and-electric-meters-resolve).
This statistic tests an association even if the rotations
are inaccurate. For each candidate word take
\(S=(C^\top J)\cdot W_t\) from its proposed gains and
the same actual readings. Score the preceding transition
instead as a control. For home 0 keep only its three
corners, still allowing shared electric and choice settings.

For a slope h give the observed word the factor

\[
 L_t(h)=\frac{\exp(h S_{\rm observed})}
 {\operatorname{mean}_{\rm retained}\exp(h S)} .
\]

Under conditional independence of the next detector vector
from the fresh word given the history, prior meters and
continuation, every retained label is exchangeable with
the actual one. Thus the conditional mean factor is one.
Revealing the next detector at the next step is legitimate
because it precedes the next allocation's effect. The
argument conditions on past comparisons, never the eventual
stopping time. A terminated or skipped step contributes one.
The product through stopping is a nonnegative test
supermartingale under this null. Average the five products
for slopes 0.001, 0.002, 0.004, 0.008 and 0.016. For a
fixed test a log value at least x has probability at most
\(e^{-x}\) under the null.

| L2 comparison | Writes scored | Both blocks, log value | Doublet only | Preceding reports | Home 0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| [All admitted](phase_choice.json) | 354 | 39.81 | 19.94 | −0.52 | −0.27 |
| [All words continue](phase_copies.json) | 269 | 31.30 | 16.75 | −0.51 | −0.55 |
| Repeated seams, all words continue | 232 | 15.06 | 6.19 | −1.56 | −0.39 |

These are natural logarithms. For the first row omitting
the longest run gives 20.15. On L1 the first row gives
1.79 and the second −0.09. The first L2 comparison
restricted to reports through 24 gives 20.65 and the rest
18.00. A second comparison draw gives 39.47 for the whole
sequence. These tests share records. The two pseudorandom
streams serve as numerical checks. The probability argument
assumes independent fair draws. The history and earlier
experiments informed the choice of questions, so these
are retrospective comparisons without a search correction.

For the [repeat test](phase_copies.py), at each launch t
vary only choices on seams where a previous odd split
occurred between 2 and \(t-13\) inclusive. Keep the
remaining opening choices fixed. Use the union of rings
incident on eligible seams. The offer list precedes the
new outcomes. An eligible seam may have an even split now,
and changes can propagate within the write. This pooled
test identifies an effect of some fresh choices in the
set. It cannot identify each responsible seam. The
[individual replay and size bounds](PHASE_RADIUS.md)
address a different question.

## 2b · Why the parent rule misses a detector effect

A fresh comparison is made at two endpoints. Give both
the choice. The [commitment rule](../../archived_laws/unison/versions.py)
imports from the three neighbours and the same home on the
following write. If these paths bounded all effects, no
holder outside both one-step neighbourhoods could respond.
For every source seam and every corner the [coverage
check](phase_copies.json) finds at least one such holder.
On L2 this checks all 480 by 162 pairs on each sphere.

Fix all other inputs. The far holder's copy would stay
fixed. All holders share exactly the same outcome, so
every corner would be unchanged by that choice. Change one
choice at a time through the full cube of continuing words.
[`cube` and `copies`](PhaseCopies.lean) prove invariance
of the whole vector under this premise. One can take the
objects compared to be conditional means. With the given
independent additive meter errors, equality of those means
also fixes the joint law. A claim about marginals alone
would need a separate hypothesis on correlations.

The measured comparison challenges precisely this implication.
Fresh choices affect subsequent visits, common loop
measurements and the commitments that contain them. The
import relation still answers which later digests depend on
a changed hand sign. Neither this test nor full scheduled
consent identifies a unique physical cone. In particular
a common reading can be distributed, and a holder might
learn it only on final delivery. Timing an effective local
measurement at the holder requires its own justification.
