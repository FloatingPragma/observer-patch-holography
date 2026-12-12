# Three equal deficits from moving two spectators

On a fresh copy of a Level 1 birth, owners 6 and 7 can each report a deficit of one third while the original lower weak product stays at 11 or moves only to 8. The central group also reports a deficit of one third. The two outer stations each held a positive colour stock before the test. **They each lost that stock and received an upper weak stock.** Reading which kind of stock moved distinguishes the three equal changes from a division of the original weak product.

This is a limit on interpreting [matched contrasts](../CHARGE_SECTOR.md#the-same-difference-survives-coloured-spectators). The three exchanges are ordinary electric operations. Controlling two of them coherently by an exchange comparison is a supplied apparatus. The released simulator did not book this circuit. [Design](DESIGN.md) · [Source and ports](source.json) · [All results](result.json)

The [one-history comparison](WALKS.md) reads the weak gap twice by exchanging the original pair on a direct and an indirect path. A second test checks which cut inventories must return before an observer can infer whole-gap changes.

## Source and receivers

On the complete Level 1 sphere of release `20261203-electric-seams-v1` (manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`), owners 10 and 11 recorded strict receipts 18 and 24 at rank 32. Both use gateway slot 1, with material ports 0 and 2 respectively. Owner 10 started double and 11 vacant. Both ended single. The archived primary electric shot was zero at both ends. Rank orders services and supplies no elapsed time.

Keep the 80 owners and 105 enrolled links. On fresh preparations put an upper weak stock U at each of 8, 9 and 4 and an alternating three-colour singlet at 6, 7 and 0. All other owners outside the contact are vacant. Supply one positive third along each of the paths 6–9–11–10, 7–4–8–11–10 and 0–4–8–11–10. This balances the signed outward sum at every site. Hold free field evolution between exchanges.

Repeat the strict contact on this opening. The original partner at 10 keeps its product. On each comparison copy a sharp weak reading there identifies which product reached 11. The charged arm starts with L at 11 and U at 10, the reference with U at 11 and L at 10. Both heralds occur with probability 1/2. Each has two equally probable private coin records. The apparatus uses neither herald nor coin as a setting.

Owners in A = {11,8,9,4}, B = {6} and C = {7} compare their signed outward sums, cancelling internal links. A separate sharp measurement distinguishes colour from weak occupancy and locates the lower product. Report differences as charged arm minus reference. Partner 10 contributes +3 to the difference in thirds and owner 0 contributes zero. This accounts for the balance of the full sphere.

## Which exchange happened?

Let S exchange the active product at 11 with the probe at 8. Let T exchange both target pairs 9–6 and 4–7. Every term also advances the corresponding electric reading by the incoming charge difference and the reverse reading by its negative. S and T are commuting involutions on the stocks and their links. The sign projectors of S therefore give the following reversible control.

$$
F=\frac{I+S}{2}+\frac{I-S}{2}T
 =\frac{I+S+T-ST}{2},\qquad F^2=I.
$$

A supplied two-path comparison can write the sign of S into a control bit, apply T on the odd sign, and undo the sign comparison. This requires coherent control across the three links. Neither the history of the control nor any other path label may survive the undo. Different final stocks or electric records always distinguish terms. A separate return test applies F twice without a measurement between the two applications.

On the reference, exchanging U with U leaves every record unchanged. The two T amplitudes cancel. The absolute reference readings at A, B and C are (0,1,1) in thirds. On the charged arm the four final records differ. Their relative amplitudes are +1/2, +1/2, +1/2 and −1/2 in the order below. Each row has conditional probability 1/4, or probability 1/8 including the source herald.

| Final record on the charged arm | Lower at | Outward changes at 11→8, 9→6, 4→7 | Absolute A,B,C | Difference A,B,C |
|---|---:|---|---|---|
| Idle | 11 | 0,0,0 | −3,1,1 | −3,0,0 |
| S | 8 | +3,0,0 | −3,1,1 | −3,0,0 |
| T | 11 | 0,+1,+1 | −1,0,0 | −1,−1,−1 |
| ST | 8 | +3,+1,+1 | −1,0,0 | −1,−1,−1 |

In the last two rows the measured changes in colour counts are (+2,−1,−1). Subtracting one third per colour from the electric difference gives (−3,0,0) in thirds. Reversing just the two target exchanges on these outcomes gives that same electric difference directly. All six colour assignments and their alternating signs are included. A single ordered assignment would give the same cut probabilities. This test makes no identification of a colour singlet from those probabilities.

## Controls and scope

* Each of the eight fixed swap words gives (−3,0,0) when applied equally to both heralds, including words moving both colours. One controlled target gives either (−2,−1,0) or (−2,0,−1) on transfer.
* Deliver the original product along 11–9–6 or 11–8–4–7 on both heralds. The same detector places the whole difference at 6 or 7 respectively. Both arms now move the same colours. Suppressing just the field write on 9–6 breaks balance at both ends.
* Give the four words orthogonal route records, with amplitudes of magnitude 1/2. The probability that both colours move is then 1/2 on either herald. With the coherent circuit it is 1/2 on L and zero on U. Applying the coherent circuit twice restores all amplitudes on each coin and herald, including the link words.
* Under a shared fixed sequence of exchanges and ordinary repairs, the two mismatched singles move by permutations. Coin-matched bystander operations have identical inputs. The difference on a cut excluding the partner is zero or the initial weak gap, for any assigned sharp responses. F is a common circuit, yet the target moves are correlated with the source. Extending the fixed-sequence result to arbitrary coherent routing would be incorrect.

This example resolves a possible misreading of the elementary charge test. It uses the [registered electric assignment](../../../SPEC.md#electric-seams). Neither the physical value of the weak gap nor its equality to a separately measured parent follows from the permutation argument. The three deficits do not demonstrate fractional daughters, and a colour correction by itself would not identify an arbitrary additional carrier.

## Reproduce

Run from the RER root. The [Python comparison](compare.py) checks a digest over 192 fixed paths and 48 actual-delivery controls from the [Collider](native.mjs). Each path retains the strict term, all occupied sites, every nonzero oriented link and the five cut readings. The coherent calculation is exact in the supplied comparison. No finite-trial error bar is inferred. The last command reauthenticates the compact source using the [mounted archive](../../../RUNS.md#local-data-and-collider) and the sibling Collider checkout.

~~~sh
row=model.candidate_laws.reciprocal_seam.openwave.row_01.contrast_routing
.venv/bin/python -B -m "$row.compare"
.venv/bin/python -B -m unittest "$row.test_routing"
node model/candidate_laws/reciprocal_seam/openwave/row_01/contrast_routing/native.mjs --archive "$ARCHIVE"
~~~
