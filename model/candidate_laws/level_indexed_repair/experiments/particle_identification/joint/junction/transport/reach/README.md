# How far can one payable unit take a sign?

On Level Indexed Repair v0.1, **at most three distinct stations can hold both the entire ternary change and the sole payable unit in succession**. The first and last are at most two contacts apart. The intervening payments can take a longer route. On 33 prepared paths three stations do meet this test. The final law remains open.

This is a limit on the [85-station meter](../../../../charge/README.md) with one free excess. It leaves open a distributed excitation, several active payments and other conserved readings. A contact counts a payment route. No proper length, proper duration or electric coupling enters this comparison.

## 2a · What the three observers read

Let the nonzero change be $m$, with addition modulo three. Compare to a fixed reference. A station qualifies when it alone has the whole change, it can pay one task immediately and no other task is payable. Every ordinary payment to a site $v$ transfers $q_v$ of sign from the payer to the receiver, including the payer's door change. The coefficient $q_v$ is the measured response per stock unit. A zero coefficient still allows a sign in the door reading.

For example, put two grants at the vacant S = 32670726. Its coefficient is −1, so the change is +1. Put one resident at J = 32670723, T = 33358340 and the four intermediate stations in the table. The final payee starts vacant. Use the doors in the [plan](PLAN.md).

| Comparison | Station with the full change | Station able to pay |
| --- | --- | --- |
| Release | S | S |
| S pays J | S | J |
| J pays S on its first credit | J | S |
| S pays 32670725, then payments go through 32670748, 32670751 and 32670744 | J | Each receiver in turn |
| J receives a second time | J | J |
| J pays T on credit two | T | T |
| T pays 33358343 on its first credit | T | None |

J's first reply gives S a third unit of signed input over the opening, bringing S back to zero. The opposite change appears at J until J pays T. A single grant at the vacant S gives no payment. One grant at an occupied S instead starts with sign $q_S$ and encounters the [earlier obstruction](../BALANCE.md).

## 2b · A misleading arrival

In all 66 favourable exposures including the two receiving priorities, omit the resident just before J on the long route and T hears nothing. Restore that resident and put the two grants at J instead of S. **T and its payee get identical complete books** in the successful and neutral releases. J now pays S and T on credit zero. The changes at S and T are opposite. Comparing J's own credit on the matched payment to T distinguishes zero from two in every pair. The source of the funding and the reference preparation are supplied. T's local books alone do not measure that source.

The [396 releases and controls](books.json.gz) also cover 33 oppositely ordered paths under both priorities. On each, J holds both readings on credit two and its next issue misses T. For a separate [210 pairs of preparations](direct.json.gz), start J pointing at T with one resident. Compare to a vacant J one door ahead as in the [one-door assay](../handoff/README.md). Place one resident at T in both arms. One grant at each arm's J produces the full change and one task at J in the first arm, then at T. T pays one more witness. The second arm is silent.

## 1 · Exact bound with an open exterior

Fix a reference that stays unchanged. Start at any qualifying station S, whatever preparation got it there. Allow arbitrary ready doors, passive residents and detours. There are no later grants or interventions. One surplus now moves until it encounters a vacancy or a collector. For the upper bound allow the final receipt into a vacancy too. A collector has zero coefficient and cannot acquire the sign. Assume the initial signed change is confined to this calibration, whose 36 weighted stations and 49 working neighbours include every possible nonzero location.

For each sign, test each ordered pair of distinct stations S and W. Use the [contact count argument](../BALANCE.md) with one change. The sign at S can be independent of its stock coefficient. In that proof replace $q_S$ in the balance equation by $m$. If $r$ is +1 at S, −1 at W and zero elsewhere, with $a_i$ sent to $v_i$, $b_i$ received and $d=\sum_i a_i$, require

$$
\sum_i b_i=d-r,\qquad mr+q_u(d-r)-\sum_i q_{v_i}a_i=0\pmod 3 .
$$

The first equation counts actual movements in this segment, even when a resident at S was absent from the reference. The second compares the full signed changes at its ends. Arbitrarily long walks still have at most 24 payments per direction in the 148-station comparison. The exterior counts remain free within these bounds. The [finite elimination](../all_lengths.py) matches the two books on each internal contact and splits ambiguous rows exhaustively. For each surviving pair it repeats the feasibility test requiring at least one payment through **each** source door. None survives that extra condition.

| Sign | Ordered pairs | Survive counts | Survive order and have a paid example |
| --- | ---: | ---: | ---: |
| +1 | 7,140 | 111 | 96 |
| −1 | 7,140 | 126 | 108 |

The [checker](check.py) verifies that every surviving count table has endpoints of one of three types. The coefficients go from $-m$ to zero on one contact, from zero to $m$ on one contact, or from $-m$ to $m$ across a unique common neighbour J. This already bounds a sequence of distinct locations by three. Any two of its locations in time order must pass the same test. In particular W in the [earlier six guides](../../../../charge/transfer/second/extension/README.md) has coefficient $m$. **No number of additional passive residents can carry the full change from W to another working station.** A later return to W itself is a separate question.

### Which two-contact transfers actually work?

For the last type write T for the endpoint. The absence of a full turn at S limits S to two issues. No directed edge can repeat. The first repeat would need a fourth departure from its payer. Away from S that requires four arrivals over three contacts, hence an earlier repeated edge.

T has coefficient $m$ and pays only zero-weight neighbours. It must receive once modulo three, hence exactly once. It has no departure before that arrival, by work balance. Immediately before it, the payer held the whole sign and the moving excess. The count test from S to that payer leaves only J. Thus J receives at most twice, once from each neighbour other than T. J must pay S as well as T to finish with zero change. **J must pay S first and T second.** This rules out 33 of the 66 two-contact possibilities.

The reverse inclusion uses paid records. The [reader](books.py) reconstructs the chain from both ends of each payment, checks cyclic doors and compares accumulated transfers with local stock and door changes. It matches the exact set of ordered triples (sign, start, end) left by the proof. There are 66 transfers from a station of weight $-m$ to a neutral relay, 105 from a neutral relay to a station of weight $m$, and 33 from $-m$ to $m$. These are possible locations across preparations. Concatenating independently prepared examples need not work.

## Replay

Run `python3 -IBS check.py` here for the finite exclusion and both archives, or `python3 -IBS books.py` for the recorded examples alone. Run `python3 -IB run.py` with NumPy and the native compiler to repeat the 816 preparations. The two physical collars of widths four and seven give identical books. All other working stations start vacant. Only the original grants enter. The payments end inside the collars or at an actual collector. The [calibration](../../../../charge/books.json.gz) fixes the orientation. No run uses an added particle label or a scheduler time as a reading.
