# Which exterior records distinguish the central source?

**The repeat frequency at 483 suffices when the total and the wall pressure stay fixed.** In the same experiment every single-stop comparison by all four outside holders together on fresh unprobed copies can stay unchanged, at either stop and after any number of undisturbed sweeps. A single snapshot loses information required by the entropy balance. The history supplies it.

[Recorded probabilities](outside_history.json) · [Protocol](outside_history.py) · [Independent propagation](test_outside_history.py) · [Entropy checks](test_outside_balance.py) · [Finite proof](OutsideHistory.lean) · [Pulse control](../row_27/outside_pulse.md) · [Two observers and arbitrary inputs](two_replies.md)

## 2a · Which letters to keep

Use the [Level 4 guide](steady_source.md) 288–291–290–481–483–480 numbered 0…5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups with fixed exterior, equal charges, matched preparations, aligned launches and supplied colour frames. A serves 12 and 34. B serves 01, 23 and 45. Everyone counts continuing records, including waits. Use copies which repeat after an unobserved sweep. The [positive mixture of ages](steady_source.md) also works for steady means of colour-invariant effects. The snapshot exclusion below uses actual sweep-periodic preparations.

Let o, m and i be the active odd probabilities on the outer, next and central contacts. The two sides agree in steady invariant comparisons. The [exchange balance](steady_source.md) gives the common ordered central score Q, total H and pressure o,

    Q = o + m + i,           H = 10o + 4m + 2i.

A pair about to enter B has the same odd mean before A on these preparations. B preserves that mean and the next A launch repeats the preparation. This concerns the unmeasured comparison. Use fresh copies for every new trial.

* Choose uniformly among the [four common bases](one_visit.md). Just before A have 288, 291, 483 and 480 write a,b,c,d respectively. Immediately after A have 291 and 483 write u,v on that same copy. Neither central observer is probed.
* With [x=y] equal to 1 for a match and 0 otherwise, average the following five scores over all trials.

      o = 1 − [a=b] − [c=d]
      m = 3 − 2([b=u] + [c=v])
      i = 1 − 2(4[u=v] − 2[b=v] − 2[u=c] + [b=c])
      Q = o + m + i
      H = 10o + 4m + 2i

On a fixed basis the post-A replies have exactly the letter statistics obtained by independently choosing the recorded letter or the corresponding incoming inner letter with equal chances. The measured outside letters remove interference in these particular diagonal probabilities. There is no claim that the two unmeasured letters existed as a joint record in every basis. Expanding the four chances shows that the parentheses in i recover the inner match. Averaging a common-basis match gives (1−p)/2 for odd probability p. This verifies all five readings against independent direct propagation.

In the [receipt](outside_history.json) the 729 bins are in lexicographic a,b,c,d,u,v order, letters 0…2. Divide by 10¹¹ and renormalize for rounding. A total variation error ε in each arm changes the five means by at most (2,4,18,20,56) ε per arm, from the ranges of the scores. Double those bounds for differences. For instance, ε below .000005 resolves the .0003130 change of Q in the fixed-total pair. This is a required accuracy, with no finite sample size assumed.

## 1 · Why one stop fails

Prepare the [ordered reference](ordered_reference.md) just before A. Write F=BA, omitting the common electric phase, and form V with the rational coefficients in each receipt in order I, Re F, Im F, …, Re F⁷, Im F⁷. Real and imaginary parts here are Hermitian parts. Use the reference plus t V/729 for |t| ≤ 1/32. Each V commutes with F, has trace zero and operator norm at most one by the unit absolute coefficient sum. The reference includes more than .034 of the uniform mixture, so both signs are admissible.

One supplied preparation replaces |t| of the uniform component by (I + sign(t)V)/729. Select a term by its absolute coefficient. On uniform input use success operator (I + z Fⁿ)/2, with z the signed coefficient's sign times sign(t), multiplied by −i for an imaginary part. For n=0 use F⁰=I. The aggregate success rate is 1/2 from the zero trace. Conditioning the mixture once gives the stated replacement. This requires controlled preparation with common phases compensated and failures separately counted. No later detector trials are selected. Subsequent visits use the unchanged law.

Trace each basis term against all 24 permutations on 0145 before A and before B. Reducing a six-slot permutation over 23 leaves an outside permutation times a factor 3 for each closed discarded loop. Thus the reduced difference belongs to the span tested. Zero against that entire span implies zero squared norm, including when its generators are dependent. The [exact trace calculation](outside_history.py) finds rank 12 on the 15 real columns. Adding m and i gives rank 14. With H fixed the first 13 columns already have rank 13, so powers through six cannot give this fixed-total example in this family. The [separate check](test_outside_history.py) directly contracts all outside matrix elements at both stops.

| Fixed reading | δo | δm | δi | δQ | δH |
|---|---:|---:|---:|---:|---:|
| Total H | 0 | −.00500841 | +.01001682 | +.00500841 | 0 |
| Repeat | 0 | 0 | +.00665808 | +.00665808 | +.01331615 |
| Central Q | 0 | +.01401773 | −.01401773 | 0 | +.02803547 |

These are slopes per t. Divide by 16 for the plus arm less the minus arm in the receipt. At fixed repeat even the two-site inputs on either A contact agree between arms. Their difference is invariant under common rotations, hence in the span of identity and swap, and both traces vanish. A single holder's temporal instrument across that visit therefore cannot detect this direction. The common outside history can. A probe left in place during a sweep is a different experiment.

## 2a · A finite entropy test at fixed H and o

For the left ordered [27-label detector](exterior_balance.md) on 291–290–481 take probabilities x before A on independent copies. Its reference x₀ is Gibbs for the ordered score with β=2 ln(2)/3. On other copies have **483 alone** write c,v around A, in the same randomly chosen basis. Keep the nine pair probabilities y. Alternatively use 291 for the opposite triple. Ignoring the other outside letters has the same statistics by locality. The repeat probability r and changes obey

    r = (3−m)/4,        ΔQ = 4 Δr + ΔH/2 − 4 Δo.

The reference pair 34 lies in the other calibrated triple. Common rotation symmetry gives y₀ equal to r₀/3 on the diagonal and (1−r₀)/6 elsewhere, r₀=.6894868592. These reference probabilities are all positive. Write S and E for the Shannon entropies of x and y in nats. Then

    K = 4β / log(2r₀/(1−r₀)) = 1.239809119,
    ΔS + K ΔE = β(ΔH/2 − 4 Δo) − D(x∥x₀) − K D(y∥y₀).

This follows by averaging the two reference log probabilities, then subtracting the relative entropies. [Lean theorem measured](OutsideHistory.lean) proves the identity, positivity of K and strict inequality below the linear bound whenever either distribution changes, including zero bins. Its hypotheses include the score, repeat and stationary identities above. No uniformity of the later y within either class is imposed.

At fixed H and o the first variation vanishes in both directions. The nonzero fixed-total slope makes K unique for these two instruments. At t=+1/32 the independently computed changes are ΔS=+.00007227947 and ΔE=−.00005833861. Their weighted deficit is .00000004927. At fixed repeat the same observer's entropy stays unchanged while ΔS=+.00009599826. Dropping H or its equivalent would miss this control.

## 2b · Which inference is still open?

A putative area and volume derived solely from the undisturbed outside register and H would both stay fixed on the first pair. They cannot satisfy a saturated stationary entropy law with this varying S. The nine-letter-pair history admits an exact cancellation at first order. Compressing it to a repeat bit instead gives K=2.317090206. Choosing which records count is consequential.

H and pressure are exchange readings. Holding them fixed still needs an independent link to fixed proper volume. The [Einstein hypotheses](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1026-L1046) also require a physical screen area, shared stress and normalization. A repeat record supplies a candidate for an entropy comparison. It does not by itself set a unit of area. See the [regional calibration test](regional_scale.md).

Reproduce from RER, with the Lean command run in its Lean project as described in the proof file.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.outside_history"
.venv/bin/python -B -m pytest -q --pyargs "$p.test_outside_history" "$p.test_outside_balance"
~~~
