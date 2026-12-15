# Can three homes synchronize by retaining the same trial?

**2a · 7,123 accepted copies per stop suffice for this
instrument on all eight receiving groups and both cadences,
with probability of any false match below .01.** The
bound uses a fixed correspondence of copy ordinals within
a packet. A separate test can certify the mapping from
the observed answers alone, without the archived rates.

[Design](JOINT_PLAN.md) · [Calculation](joint.py) ·
[Independent checks](test_joint.py) · [Inputs and earlier test](README.md)

## What changes at the detector?

Use the same eight archived receiving triples, the same
two-quantum arm controls and the 241 stops in the
[local comparison](README.md#which-observer-records).
Assume the conditional law in each arm describes
repeatable accepted preparations. Stop one copy and let
the three homes each read whether they hold the lower.
The three projectors commute and sum to identity on
the one-lower sector. Exactly one answer is yes.

Group the answers at each home into packets. Preserve the
order of copies within a packet. Use fresh independent copies
across stops. Every home uses the same ordering of those
copies, starting again at ordinal one in each packet.
This supplies no shared stop number. The controller that
can end the joint preparation and preserve those ordinals
is an extra resource. No such trial lists occur in the
published rates. Matching is a prediction for this
instrument on prepared copies.

The middle home gives 32 consecutive packets on its own
list. The two end lists have fresh local origins. Use
[the same windows](README.md#read-the-relative-labels),
with each end allowed 25 starts and two strides.
For every proposed triple of packets check each copy.
Accept a proposal only if the three bits sum to one on
every copy. Once the end clocks are registered, predict
the middle bit by complementing the union of the two end
answers. Two affirmative end answers invalidate a match.

The home that retains every second stop still uses
independent preparations at consecutive endpoint stops.
An unchanged probability on an idle contact need not
give the same answer on a different copy. This breaks
the [four-way tie](README.md#which-apparent-matches-rely-on-a-numerical-effect)
in the frequency experiment.

## Why these copy counts suffice

On each copy choose one of the four T₂ arms uniformly for
the whole triple. At home i let p be its yes probability
after mixing arms. The absolute signed contrast is at most
the sum of the four yes probabilities. Applying the same
argument to no gives

    min(p,1−p) ≥ |T₂|/4.

Let t be the stored contrast in millionths and E the
[allowance](README.md#which-apparent-matches-rely-on-a-numerical-effect)
in the same units. Use the lower bound

    q = max(0,2|t|−2E−2) / 8,000,000.

This admits rounding and any T₂ within the stated envelope.
It supplies no bound on a different untruncated field law.

For a proposed comparison using unequal true stops,
at least one of the three homes is alone at its stop.
Condition on the two other answers. At most one value
of the independent bit can complete a sum of one. Thus
the probability of rejection per copy is at least q
for that home. Use the largest such bound on that row.
Select rows in descending order of this bound, skipping
any row that reuses a true stop already selected. This
selection belongs to the proof of sensitivity. The
detector has no access to the true stops.

The retained rows have independent trials. With M copies
the probability of passing a wrong assignment is at most
exp(−M Σ q). Across the eight fixed window pairs, two
cadences and 2,499 wrong assignments each, the least
retained sum is 17,972 / 8,000,000. With M = 7,123 the
exponent is at least 16. The union bound is at most
39,984 exp(−16) < .01. Both cadences may reuse the same
13,733,144 accepted joint preparations. This sufficient
count concerns the specified offsets and windows.
It omits rejected preparations and apparatus costs.

## A check requiring no arm contrast

Suppose the copies at each stop are independent draws
from a fixed distribution for that stop and independent
of other stops. Condition on all the observed yes counts.
A lone home's string with k yes answers is uniform on the
binomial(M,k) strings. It is independent of the strings
at other stops. The two other strings require at most one
specific string to pass.

For each assignment demand two distinct rows on which
each of the three counts satisfies

    binomial(M,k) > 100 × 39,984.

Two affine maps with distinct parameters can agree at
most once. For a wrong assignment at least one of these
two rows splits the stops. Fix such a row using only
the counts and the true mapping in the proof. Conditional
on the counts, the probability of passing that row is
below .01/39,984. The union bound remains valid even when
the informative rows are chosen after seeing all counts.
For 64 copies, between 5 and 59 affirmative answers per
home on two rows suffice for this check. It controls
false acceptance and allows an inconclusive outcome.

## Detector controls

With seed 2026121502 the following are synthetic alternatives.

* Choose the paired alternative from the idle-contact test.
  Give each endpoint marginal |T₂|/4 and the remaining weight
  to the middle. With mixture p the four arm vectors are
  p+T₂/4 twice and p−T₂/4 twice with matching signs.
  The tests check nonnegativity and normalization.
  This saturates the endpoint inequality on that contrast.
* Give each home equal probability and use 64 copies.
* Keep the lower at the middle home for all 64 copies.

On both varying releases all sixteen fits are unique and
correct, the count-only check passes and all sixteen reserved
middle packets per fit agree bit for bit. Rotating the right
home's copy ordinals by one leaves no match on either release.
On the frozen release all 2,500 assignments tie with or
without the rotation.

This registers packet labels inside a triple under the
specified stopping rule. It leaves the rate between
independent triples, the time of flight and the common
charge price undetermined.

Run from the repository root with

```sh
python -B -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.joint
```
