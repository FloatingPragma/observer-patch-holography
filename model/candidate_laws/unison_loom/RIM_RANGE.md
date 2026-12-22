# How often can two homes compare a fresh result?

**In one Loom settlement, homes 206 and 207 record 16 alternating
comparisons after an early unresolved choice.** A particular
description of this pair permits at most 13. It places the homes
at fixed comoving positions, treats each fresh result as a local
signal and assigns the choice one bit of area on a round boundary
about 206. The area scale comes from extending the horizon formula
to 320 homes. At least one of these assumptions has to give.
The count needs no clock calibration or surface field.

[Plan in stages](RIM_RANGE_PLAN.md) · [Records](manifest.json) ·
[Paths and earlier witnesses](rim_chain.json) · [Lean implications](RimRange.lean)
· [Clock predictions and alternatives](RIM_TIMING.md)

## 2a · What home 206 reads

On L2-6093, 206 and 207 meet in local write 11 before
207 compares with 205 on seam 447. The odd total lets
either partner keep the extra unit. **At 206's next meeting
with 207, on seam 449 in write 12, it reads an incoming load
of 2.** Reversing that earlier choice predicts 1. Both
outcomes allow the same local report at 206 through write 11.

Here are the later receiving versions, starting with a
comparison from 206 to 207 and alternating direction.

~~~text
31  33  35  51  62  68  69  77  84  88  90  96  129  136  139  158
~~~

At each of these contacts an earlier odd split at the sending
home in that write changes what the receiver can read. At 158,
206 receives 0 where the reversed choice predicts 1. The records
give the loads exactly in the instrument's integer alphabet.
Each alternative is a separate calculation with one choice
reversed. There is no claim of 16 trips by one object.

From the repository root run
`python -B -m model.candidate_laws.unison_loom.crossing_view loom-crossings.html`.
Open the file and step through the readings. Try half a bit
and zero. The [builder](crossing_view.py) checks the displayed
comparisons against the deliveries. All four settlements are
available [for download](https://floatingpragma.ai/experiments/lss202-data.html#data-loom).

## 1 · Which changes survive repair?

Read the [two deliveries](latency.py) to 0 and 319 after each
full settlement from random initialization. Check their receipts
and the commitment to the active records. Use each origin's
version for order alone. The contacts, gains, signs and closing
votes come from the [unchanged law](law.py). These are retrospective
tests. The second outcome was never added to a journal.

For an early observation use local writes w from 2 onwards.
Write 1 initializes the links. Call the receiver D. Its neighbour
C meets D before an odd split with E. Reverse the opening
contrast at C and E, holding the other split signs fixed.
Use [the two intervening comparisons at each end](repeated.py)
to check the following.

* Until C and E meet again, all other gains are unchanged.
  Their two displaced loads sum to the original total, so
  the loads rejoin at their next meeting. Consent and the
  stopping write agree. The field readings may later differ.
* No sequence of later contacts in w carries the change to D.
  D's earlier contacts, opening links, parents, local gains,
  closing electric readings and vote are unchanged under
  the same local noise. The loop reading uses the links
  before the update. There is no changed hand reaching D.
  The local active payload through w admits both choices.
  Later mail is outside this comparison.
* In the next write D reads a different incoming load from C
  under the two choices. Count only these cases.

The [reader](rim_range.py) finds 367, 315, 292 and 282 cases in
the four runs below. Selecting the earliest per D, with ties
by C then seam, gives 178, 166, 163 and 152. The opening
difference of two independent equal-mean Gaussian readings
admits both signs with equal probability. Couple later draws
by contact and detector. Changing which hands trigger can
change the order of simulated draws. This support argument
does not require a second run with the same random seed.
It gives two possibilities for the selected load. It gives
no entropy of the entire exterior conditional on a future
transcript.

## 2b · How the observers order the crossings

The [path reader](rim_chain.py) uses three kinds of later
comparisons. Each begins after the sender's preceding version
and ends by the receiver's version containing the reading.

1. **Isolated.** Require the same two-write test as above.
2. **Next write.** Allow other gains and the later stop to
   change. [Replay through the next contact](rim_pairs.py)
   and require that both outcomes admit it. D is still
   unreachable from the altered split in the first write.
3. **Within a write.** Use an earlier split that changes
   what another partner receives in the same write. Require
   no path from that split to the receiver before the contact.

Concatenate only at a common home where the preceding receipt
has closed by the next departure. Start at D's early closing
version. The early contrast establishes the alternatives.
Its resolution at the next comparison is separate from the
count of later legs. The two delivered journals agree on
the events used. A local causal reading further requires
that the result becomes available at the sender after the
previous version and must reach the receiver before it
closes. A joint nonlocal measurement or a common earlier
source with preassigned answers can evade that premise.
No missing contact has to be spacelike.

Each entry gives the longest alternating path on one pair
followed by a path through the network. The last column
allows both next-write and within-write readings.

| Settlement | Active writes | Isolated | Next write | Within a write | Both |
| --- | ---: | ---: | ---: | ---: | ---: |
| L2-6093 | 165 | 4 / 4 | 12 / 14 | 16 / 18 | 16 / 30 |
| L2-7093 | 87 | 2 / 2 | 9 / 9 | 11 / 14 | 11 / 15 |
| L2-8093 | 66 | 3 / 3 | 10 / 10 | 9 / 10 | 11 / 15 |
| L2-9093 | 44 | 3 / 3 | 8 / 8 | 9 / 9 | 11 / 11 |

For the network, first choose an event where the path starts.
Count a pair's distance only if an earlier exterior comparison
on that pair can reach this event along verified contacts and
local order. Other legs can connect the path at zero cost.
The [evidence](rim_chain.json) includes a path to that start
for every counted pair. At home 273, version 45 on L2-6093,
eight such pairs permit 30 counted legs among 35.

[Independent tests](test_rim_paths.py) replay the changed
loads in disjoint contact layers with the opposite service
order to the serial scan, propagate possible influence
forward, check the stored paths and recover the maximum for
each single pair by working backwards. The network result
needs only the exhibited path.

## What the expanding interpretation predicts

Use a spatially flat expanding chart with finite remaining
comoving light travel distance
\(m(t)=\int_t^\infty c\,dt'/a(t')\). At the early event e
the physical horizon radius is \(R_e=a_e m_e\). Suppose
C is outside a round ball centred on D on this slice.
Let r and d be its radius and the separation of the two
homes in units of \(R_e\).

Suppose also that the unresolved choice costs k bits on
this particular physical boundary with nonnegative overhead b.
Apply only the lower inequality of the
[capacity argument](../../archived_laws/unison/proofs/common/settled/relay/Capacity.lean).
With B bits on the horizon this gives

\[
 k+b \le B r^2,\qquad r\le d,\qquad d\ge\sqrt{k/B}.
\]

The [small-sphere extrapolation](LATE_SIGNAL.md#area-and-one-planck-time-per-write)
sets \(B=320(1.6309682414)/(4\ln2)=188.23918\).
At k = 1 the radius must be at least 0.072886 of the horizon.
The corresponding length is only \(\sqrt{\ln2/\pi}\,\ell_P\).
Both the extrapolation to this scale and the identification
of D's exterior count with this area cost require evidence.
[Bousso's bound](https://arxiv.org/abs/hep-th/9905177)
concerns entropy on light sheets. His
[proposal for positive vacuum energy](https://arxiv.org/abs/hep-th/0010252)
concerns total observable entropy. Neither identifies this
local load comparison with a horizon measurement.

For fixed comoving positions every later signal across
this pair uses at least \(d m_e\) in comoving distance.
Along a causal path the available intervals telescope.
The final receiver still has positive remaining time.
Consequently N such legs require

\[
 N\sqrt{k/B}<1,\qquad \boxed{kN^2<B}.
\]

No synchrony of the version numbers, steady clock rate,
instantaneous turnaround or equality in the area bound
is used. For a network take a common upper bound B on the
earlier horizon capacities. Each counted pair has
\(m_e\ge m_{\rm start}\) by its path to the start. The same
sum applies with that starting distance. [Lean](RimRange.lean)
proves the conditional inequalities, including the 16-leg
contradiction for any positive B at most 189. The archive
checks and the assignment of the geometry are separate.

* For **16 legs** the cost must be below 0.73531 bits at
  this B, or B must exceed 256 at one bit. For **30 legs**
  the corresponding bounds are 0.20916 bits and 900.
  Half a bit removes the first discrepancy. The network
  still exceeds the allowance.
* If each home moves with peculiar speed at most \(v c\)
  in the same slicing, its displacement from the early event
  is at most \(v m_e\). Each counted leg still costs at least
  \((\sqrt{k/B}-2v)m_e\) when this is positive. At one bit
  the speed limit must exceed \(0.00519c\) for 16 legs
  and \(0.01977c\) for 30. These are conditional bounds on
  a common limit. No speed was measured here.
* If every new parent commitment requires a physical signal,
  a path of h contacts between the ends gives at least
  \(\lfloor(T-w)/h\rfloor\) legs by the last active write T.
  At one bit this fails for 596 of 659 earliest neighbouring
  reports (h = 1) and 102 of 127 four-home reports (h = 3).
  This stronger premise is unnecessary for the 16 comparisons.
* With no lower cost on a local rim, arbitrarily small
  separations remain possible as in the
  [consent comparison](CONSENT_ORDER.md). With fixed physical
  separations the [stationary placement](RIM_TIMING.md) passes
  the distance and timing checks.

## Does the same count establish gravity?

In the [four-home experiment](CUT.md) D's first contact
with B in C–A–B–D leaves two possible C reports when D
sees two singles (far), and one otherwise (near).
[Cut.lean](Cut.lean) gives this count for that coarse
reading. There are 418 eligible comparisons across the
settlements, with one far end per comparison. The direction
of a discrepancy follows the actual transfer.

Keep D fixed by taking A to be the lower central address.
Group by the four homes and their ordered initial loads.
Of 171 groups, 108 repeat. In consecutive visits to the
same group D switches between far and near 131 times,
68 from far to near. On L2-7093, homes 92, 81, 26 and 27
start with 1, 1, 0 and 1 in that order at both 57 and 58.
Home 92 sees far at 57 and near at 58.

At fixed overhead a boundary that fits the far report
has at least one bit to spare on the near report if its
area does not shrink. With equal weights and fixed area
the mean unused capacity is at least half a bit.
[The spare_after and two_equal lemmas](RimRange.lean)
give these bounds.
Tightness at both outcomes would predict a change of
\(4\ell_P^2\ln2\) in area. Matching four opening loads
does not fix the volume, stress or surrounding records.

The [spacetime argument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2407)
requires equality at a reference under a variation at
fixed volume. That premise can still hold for a mean
even though a rigid rim cannot be tight on both outcomes.
[Entanglement equilibrium](https://arxiv.org/abs/1505.04753)
also uses a fixed-volume variation. The [remaining
comparison](GRAVITY_ENTROPY.md) needs an independent
volume and area survey and a stress calibration in the
required frames. The present results constrain the choice
of survey. They do not establish physical gravity.
