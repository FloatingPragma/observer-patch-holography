# Do the original pairs still report one lower each?

**134,242 of 134,809 closed trees give dependent member counts after one sweep.**
These are fresh v4 predictions for the recorded patterns. No observer had to
watch a transfer during the flight. The archived observations establish the
starting labels and contact order comparisons, not the terminal frequencies.

[Receipt](member_correlation.json) · [Rebuild](member_correlation.py) ·
[Checks](test_member_correlation.py) · [Full return](group_return.md) ·
[Catalogue source](https://github.com/muellerberndt/large-defect-collider/tree/40be830/science/collective)

## The reading

Use the [same Level 202 inputs](neutral_control.md#which-copies) and field
panels as [the return test](group_return.md). Each original strict pair starts
with one lower L and one upper U, in the reported placement. Include every
internal quiet bridge, with exterior readings held fixed. Supply incoming
field f = 0 or −1 from former double to vacancy, plus the recorded strict
write of 3 if the former double now has U. On a bridge take f from L to U
when unlike, in catalogue edge order otherwise. Enrol the tree and use each
edge once in order. One sweep is a protocol stop, with no conversion to
elapsed time.

Both homes report their terminal charge on every attempt. For each original
pair count its L answers (0, 1 or 2). To test a bridge, divide the pairs at
that edge **on paper only**. Sum the counts on each side and compare with
one per pair. A change on either side requires a change on the other since
the total is fixed. If its probability is p, independent reports between the
sides with these marginals would give p(1−p) for “first side changes, second
does not”. The true probability is zero. Independence of all member counts
would imply independence of those sums.

| Closed trees with 3–8 strict pairs | Number | Witness |
|---|---:|---|
| Some bridge initially unlike | 103,742 | Choose one such bridge |
| All alike, some bridge follows a strict visit at an endpoint | 30,500 | Choose that bridge |
| All alike, each bridge precedes both endpoint strict visits | 567 | All counts stay one |

The last case follows by induction. Earlier bridges have done nothing and
the two strict visits that could alter those endpoints are still to come.
Only independent strict exchanges remain. This conclusion ends at the first
sweep. The 23 open trees and 4,698 cyclic groups are outside the comparison.

## Why a change is visible for either field

The [registered dynamics](../../dynamics.py) give transfer probability
`(g sin h / h)²` on unlike labels, with g = π/4, h² = g² + d² and
`d = ((E ± 3)² − E²)/216`. The unvisited field E on this edge has not been
written by another edge, so |E| ≤ 3 and |d| ≤ 1/8. Thus h² < .64.
Using sin(h)/h ≥ 1 − h²/6 and decreasing sinc gives **.49 < transfer ≤ .5**.
Equal labels stay with certainty. Disjoint comparisons give product
probabilities conditional on the starting word of the layer, including
electric waits that only add phases.

One can multiply and sum path probabilities here without a mid-flight
measurement. At every prefix, cutting each visited edge tells from the
current word whether a lower crossed it, and in which direction. No other
edge crosses that division. This reconstructs the unique sequence of label
changes, so distinct sequences cannot interfere at the same terminal word.
The chosen side sum changes exactly when the chosen bridge transfers.

* For unlike endpoints, require stays on all earlier contacts touching either
  endpoint. There are at most four because each home has at most three
  contacts. Transfer on the bridge then gives p > .49/16.
* For equal endpoints, choose an earlier strict visit at one of them.
  Include its partner among the protected homes. Require this one strict
  transfer and stays at all other earlier contacts touching the three homes.
  At most five stays are needed, since the chosen strict edge is counted
  at both ends and the bridge itself uses two slots. The bridge is now
  unlike. Thus p > .49²/32 > .0075.

Other visits are unrestricted. The conditional bounds hold for every allowed
prefix and the bridge itself stays with probability at least .5. Consequently
the independence discrepancy exceeds **.00375** in either panel. Errors of
at most .001 on each of the two marginal frequencies and the joint frequency
cost at most .003 in that discrepancy.

## Control and scope

The two bridge questions use canonical homes 0–2 and 4–5 in these examples.
At f = 0 the [unlike case](https://ldc.floatingpragma.ai/v4/?replay=collective&group=4078970365)
gives change probabilities .249849 and zero. The
[late bridges](https://ldc.floatingpragma.ai/v4/?replay=collective&group=4078072624)
give .249698 on each, the
[early bridges](https://ldc.floatingpragma.ai/v4/?replay=collective&group=4077605815)
zero on both. Those last two give the *same* full placement return
.12522658. At f = −1 their returns still coincide and the late bridges
give .249564 each.

This establishes correlations between the original repairs. A classical
random exchange walk reproduces the same sharp one-sweep statistics. The
test cannot identify phase coherence, binding, an upper rather than a
[vacancy throughout](neutral_control.md), or a mass.

The offline calculation uses the eight product pattern keys retained in
the receipt with the pinned member and return tables. The second command
rebuilds the keys from the Collider patterns, using each end bit as
“strict before bridge”. The result is independent of missing priority
comparisons between quiet edges. In the three direct examples the quiet
edges are disjoint. Tests also vary all 120 orders on a fork.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.member_correlation"
python -B -m "$p.member_correlation" --catalogue ../large-defect-collider/docs/LSS/data/reciprocal_seam_v4
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_member_correlation"
~~~
