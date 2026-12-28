# Can extra residents bring the whole sign and the work together again?

**After W’s first receipt, no later working recipient can hold the entire signed change.** This includes a return to W, even if the traveller takes a long detour through additional occupied stations. The result uses one available unit, no more grants and the [three-valued meter](../../../README.md#why-the-source-reading-survives) on the complete Level 202 chart of level-indexed repair v0.1. The proof allows every initial choice of paying doors. The [earlier search](README.md) allowed seven extra residents.

The [fourth station X](README.md) can read the original sign and a payable task together while other stations still record cancelling changes. If the detector can pool records from two contacts away, [six actual flights](REGION.md) recover the entire change outside W. Several available units, ordinary electric charge and electron identity remain separate questions. The final law remains open.

## 2a and 2b · What the observers can check

On each of the [six guides](../README.md), S receives one grant and U four. Compare each detector with its own cold opening. A task is available when the station can make its next payment without a grant. The prices and the identities of the first three payees on disposable copies independently identify the holding and the next door. The signed reading includes both. Its units are residues modulo three.

On guide 0, T = 33360898 holds the full change \(+1\) and the only payable task at its second receipt. Eight bilateral payments later, W = 33360908 holds both at its first receipt, from B = 33360921. B records this issue on its own credit two. The other guides include both signs. The comparison uses the order of the paired payments. It requires no conversion of receipts to physical time.

The distinction between the two meetings is measurable. T’s stock coefficient is the **opposite** of the whole signed change. W’s stock coefficient **equals** that change. When the surplus leaves W, at every subsequent working arrival at least one of the other reporters must have a nonzero change. A station that sees the expected sign locally can test this by comparing all the reporters. The calculation below uses the bilateral records at both receiving priorities. It accepts all twelve T to W transfers with the eight payments fixed. Removing T’s first issue from each transfer makes that control fail.

## 1 · A bound for any length of flight

Write \(q_u\) for the calibrated stock coefficient at register \(u\). Exactly 36 coefficients are nonzero and all are on one register lane. Each payment to \(v\) moves \(q_v\) from its payer’s signed account to its recipient’s, including the payer’s door change. Only the 36 registers and their 49 working neighbours can change their signed accounts.

Start at any one of the 36 registers W with two units and a signed change of \(s=q_W\) there alone. Every other working register holds zero or one unit. Let ordinary repair run without intervention. There is only one possible continuing surplus. It moves one contact at a time until a vacant register or collector absorbs it. We test every nonempty prefix ending at a working recipient Y, including a final payment into a vacancy. A collector has no receiving observer.

Suppose Y alone holds the full sign. Write \(a_{uv}\) for the number of payments from \(u\) to \(v\) in the prefix, \(D_u\) for the issues at \(u\) and \(R_u\) for its receipts. The path endpoints and the signed ledger require

\[
R_u = D_u + [u=Y] - [u=W], \qquad
s[u=W] + q_u R_u - \sum_{v\sim u}q_v a_{uv}
\equiv s[u=Y] \pmod 3 .
\]

All W’s neighbours have coefficient zero. Substitution at W gives \(D_W=3n\) with \(n\ge1\), even if Y is W. Hence W has used every door exactly \(n\) times. This restriction would be wrong at T. In the measured transfer T pays twice.

**Between consecutive uses of a directed contact, its reverse is used.** Start just before the first payment on that contact and stop at the third return to its payer. No directed edge can repeat up to that return. The first repetition would require a fourth issue at some station. At a different station this needs a fourth arrival and therefore an earlier repeated edge. The starting station cannot make its fourth issue before the third return. Thus the three returns use three different incoming contacts, including the reverse. The same argument applies to a prefix ending sooner. This is the [excursion argument](../../../../duration/README.md#why-three-returns-expose-the-next-layer) applied to a single available unit.

Consequently \(|a_{uv}-a_{vu}|\le1\). Outgoing counts at a station also differ by at most one by cyclic service. Follow any contact path from W to a collector at distance \(d\). The first forward count is \(n\), each next forward count can drop by at most two and the final one is zero. Thus \(n\le2(d-1)\). Splitting the actual flight after every third return to W gives at most \(n\) excursions, counting a possible incomplete last one. Every directed count anywhere in the flight is at most \(n\). This bound restricts ticket counts without restricting the number of additional residents or the route.

## The finite check

[The checker](reunion.py) considers all 36 starting registers and all 85 potential recipients. Outside that set the signed account cannot change. For each pair it keeps the 85 registers and their two surrounding layers of working neighbours, 148 registers in all. This is a set of equations on the complete chart. Contacts leading outside it can carry traffic in either direction. Only actual collector contacts have both counts fixed at zero.

At each register enumerate the issue total, all cyclic starting doors and each possible reverse count within one of the forward count. Keep the triples satisfying both equations. For a common contact, the pair of counts at one end must be the reversed pair at the other. Delete any triple with no match. Bound all counts by the largest number of turns still possible at W. If choices remain, try every surviving triple at a station and repeat. Every actual flight would survive along at least one branch.

| Distance to a collector | 1 | 3 | 5 | 7 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| Starting registers | 3 | 6 | 9 | 6 | 9 | 3 |
| Upper bound per directed contact | 0 | 4 | 8 | 12 | 16 | 20 |

**None of the 3,060 pairs admits consistent counts.** The count equations are necessary. A surviving assignment would still need a flight with the required order. For the positive control starting at T, the first forward count can be one below the largest outgoing count, so the checker allows one more than the displayed bound.

## How far does the detector have to reach?

On each guide keep the next door at every station that already paid through W’s first receipt. Both priorities give the same directions. Allow all remaining doors and any number of extra residents consistent with this prefix. Centre the region at Y, the latest working recipient. Count working contacts and require W to lie outside. Require zero change separately at every exterior register. Inside, drop the sign equation. The total is conserved modulo three, so the region must then contain the whole change. The argument at W and hence the count bound still hold.

The region must reach at least one of the 85 possible reporters. Otherwise every signed change would vanish. Expanding those reporters by one or two contacts, then removing centres that would include W, gives **114 or 138 centres per guide**. At one contact none survives. At two, exactly one survives on each guide. This bound concerns regions centred on the arriving payment, with the original paid prefix fixed. The [48 exposures](REGION.md) establish attainability and test what the region can distinguish.

Run `python3 -IBS reunion.py` here with Python 3.11 or later. The standard library suffices. The calculation reads the [two transfers](../README.md) before opening the regional records.
