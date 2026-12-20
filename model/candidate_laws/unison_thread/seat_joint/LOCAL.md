# What 242 can deduce without a message from 105

[First rule](ADMISSION.md) · [Follow-up plan](LOCAL_PLAN.md) ·
[Reader](local.py) · [All possible answers](local.json) ·
[Proof for the first rule](Remote.lean)

## 2a · First use the middle appointment

The partners of 242 in the initial ballot are 243,105,254.
In the [protected experiment](README.md) the last outgoing load
at 242 is $1-a$. If this is a single, 105 enters its final
contact vacant. Suppose 243 and 254 also finish single. Their
next priorities at 242 vanish. The middle position remains 105
exactly when 105 finishes single, except for the tied reading
$C_{168}=-1/2$ at a vacant 105. That tie has probability zero
under the continuous errors. This is one interval on 242's own
modular reference.

Thus a single at 242 and the middle appointment identify a gain
of one at 105. A gain needs that initial vacancy. This equivalence
uses the feeder sums, orders and other-neighbour conditions. The
shared journal establishes eligibility. The comparison remains
correct on [66 eligible sides](ORDINARY.md) of three ordinary L3
histories with the appropriate sign convention. The control
restoring the original ballot gave 22 false positives there.

On the eight controlled L2 masks the prediction was right 8/8,
with one positive. Restoring the ballot made three errors.
On the fresh L2 trials there were 17 eligible feeder pairs.
Dropping the condition on the two other neighbours caused two
errors among these 17. With the condition, all 13 predictions
agreed, with five errors on the ballot control.

## 2b · Keep every answer consistent with the measured order

The follow-up keeps all 192 fresh cases. Use the known fixture
of one contact left for 105 after it meets 242. The outgoing
partner load a in 242's word bounds the possible next loads x
at 105. Allow every other input from 0 to 2 and either winner.
Allow all three loads at each of 243 and 254. Use 242's own three
closing meters on 3 to compute its appointment order at 4 for
each possibility. Keep the set of $J=x-a$ consistent with
that order. Other records could further narrow this outer bound.

| Information used | Unique answer | Two answers | Three | Truth excluded |
|---|---:|---:|---:|---:|
| Feeder word alone | 0 | 34 | 158 | 0 |
| Add local meters and next order | 58 | 84 | 50 | 0 |
| Also use loads from 243 and 254 | 120 | 55 | 17 | 0 |
| Replace the local order by the ballot | 95 | 57 | 40 | 34 |

The 58 unique answers include six losses, 44 zeros and eight
gains. With the two additional reports they become 11 losses,
98 zeros and 11 gains. The [version rule](../../unison/versions.py)
incorporates preceding neighbour prefixes at the next active
commit. That rule can also bring the answer itself from 105.
Both analyses deliberately cover that message. This is a test
of which measurements suffice.

On the 8 masks and 256 interval representatives the local set
alone never gives a singleton. Adding the neighbouring loads
fixes the transfer on 4 and 128 respectively. The original
guarded test answers a narrower question about one signed transfer
and uses the known feeder sums. The set test asks for a complete
signed value without assuming the second feeder sum.
