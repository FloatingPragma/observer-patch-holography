# OW-04 · Can a released excitation still be identified?

**HOLD · Reciprocal Seam v5 · Local Partial · Expected ⚠️.** Scoped
persistence is proved on the specified preparation. No full credit,
filing or change of pin is requested. [Independent scientific review](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/REVIEW.md)
· [Proposed cell](CELL.md) · [Replay](DATA.md) · [Checklist](CHECKLIST.md)
· [Illustrated comparison](https://floatingpragma.ai/experiments/reciprocal-seam-v5-openwave-04.html)

The [dynamic criterion](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#L105) asks whether “the particle
state persists in free evolution”. Our test asks if the two observers
who receive a distinguishable colour excitation can recover it at
**every** later free stop, even while its location changes. A second
comparison can distinguish coherent motion from repeatedly tossing a
fair coin. The preparation, repeated exposure and terminal access are
supplied. The [standing decision](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/openwave/xperiments/m10_oph/research/findings/m10_4_maintainer_review.md)
leaves independent selection of the decisive ingredients to be shown.

## Which excitation reached the observers?

The [v5 Level 202 extract](data/panel.json) fixes a shared route in the
[seven receivers' reconstruction](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/README.md).
Add 1597150000 to these addresses. Observer 0 is C at 1118. The two
terminal holders F at 1117 and A at 1119 are distinguishable by their
records even though their first projected positions coincide. T at 1115
sends a colour to H at 1114. Before forwarding to F, H records its
incoming load at the encounter with X at 1161. This early record matters.

On fresh copies with the same 22 initial labels, the 23 primary
comparisons give doubles at C and H and positive singles at F and A
on 459/16384 of all attempts. The [primary replay](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/custody.py)
keeps every failure. H reaching X single identifies the original on
438/16384 = **219/8192** of starts. The 21 other apparent successes
are replacements from X. Even final labels can agree after a change
of launch colour. Shot zero contains the original handoff. Its
appointment codes 9 and 4 give no sibling readout or subsequent free run.

## Release and proof

On new copies selected **before** release, F and A are the whole
eligible connected component. Their only other enrolled neighbours,
H and C, end double. The remaining gateways abstain.
With one colour 1 at F and colour 2 at A, all charges agree,
so the link stays fixed. On the two orders 12 and 21 the
[free interaction](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/SPEC.md#release-and-detection) has stay amplitude
$(1-i)/2$ and exchange amplitude $(1+i)/2$. Its square exchanges the
orders and its fourth power restores them. On independent copies at
any count $n$ of shared visits exactly one end reads the original tag.
A reads it with probabilities 0, ½, 1, ½ repeated. An absent tag with
the same charge fails the search. A fixed tag or classical coin fails
the motion comparison.

At an odd stop, compare one more visit with and without a prior order
record. Count each label pair on all starts, assigning failed preparations
zero weight. The score $|P_{21}-P_{12}|-P_{11}-P_{22}$ equals 219/8192.
An unread position record leaves the earlier sharp probabilities intact
and gives zero on this test. For any separable input to the calibrated
last operation the score is nonpositive. [Derivation and formal steps](METHOD_NOTE.md)
· [Premises and errors](PREMISES.md) · [All recorded rates](data/custody.json)

## Where the proof stops

A separate [test of all 678 directed paths](https://github.com/FloatingPragma/observer-patch-holography/blob/d3023afd6ac0c7599c79e24c0ef73ad638041bdd/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/RETURNS.md) on the
central panel finds certain recovery at the launch address after twelve
periods on every four-home path. On each five-home path the probability
of return at that stop is 176069/2097152 (about 8.4%).
Returning to one address is a stronger test than retaining identity.
This result establishes neither binding nor survival under arbitrary
outside interactions. The release was chosen retrospectively. Establish
a selection rule independent of the persistence result and show who
can initiate the release and read the terminal comparison.

From the repository root run the three offline checks.

~~~sh
python3 -I -B openwave/4/v5/verify_manifest.py
python3 -I -B openwave/4/v5/headline.py
python3 -I -B openwave/4/v5/test_headline.py
~~~

[Evidence revision](PIN.md) · [Execution receipt](RECEIPT.json) ·
[Review and remaining gates](REVIEW.md)
