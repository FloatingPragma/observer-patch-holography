# How many later answers could balance the interior gain?

**Counting possible answers gives no compensation on the two steady pairs if the old record frequencies agree.** Even weighting later answers by their probabilities, a single-copy reader needs at least 17 possible later answers for F and 10 for the control at zero slack. One tested observer can record 32, but the probabilities change too little.

[Lean support proof](WordSupport.lean) · [Shannon calculation](word_support.py) · [Results](word_support.json) · [Checks](test_word_support.py)

## 2a · What one exterior observer can tell

Use the [two repeat preparations](exterior_pair.md) on entry 1235 with the same six named holders, clocks and supplied calibration. These are simulated follow-ups. The old record W is the sharp letter at release before B. On the **same** copy record five more letters Y at continuing counts 1,3,4,5,7. Count waits. Keep every outcome. Use a fresh copy per trial. A second copy giving three exchange signs belongs to the independent interior reconstruction.

The first letter has the same probabilities on both arms of each pair. The table gives the decrease of H(Y | W) in nats, from low to high. Reflection gives the same answers at 6 and 5 as at 1 and 2. The counts are per first letter.

| Holder | Possible continuations | F | −V₀ |
|---|---:|---:|---:|
| 1 or 6 | 8 | .017407 | 0 |
| 2 or 5 | 32 | .009842 | .004207 |
| Full interior gain to balance at zero slack | | .924138 | .715167 |

For a common ceiling on S+J, let d₀ bound the reference deficit and d₁ the second excess. Subtracting the bounds gives ΔS ≤ d₀+d₁+J₀−J₁. A loss of .009842 in J leaves at least .91429 nats to explain on F at holder 2. This tests a proposed exterior term, conditional on the same physical interior, volume and ceiling.

## 1 · Support of every fixed instrument

The two component preparations are the normalized positive and negative parts of the same difference. For any complete transcript let u and v be the component probabilities under one instrument. Include the old word, the later answers and every adaptive decision. The weights are

    p₀ = (u + 4095 v)/4096,      p₁ = (u + v)/2.
    (2048/4095) p₀ ≤ p₁ ≤ 2048 p₀.

Thus each old word admits exactly the same positive-probability continuations under either mixture. [Lean](WordSupport.lean) checks this for arbitrary nonnegative u,v. With matching old weights the mean log count is unchanged, so **all** of ΔS must fit in d₀+d₁. Any fixed finite number of independent copies has the same support conclusion by expanding the product mixtures. Exact support is a consequence of the preparations. An absent count in a finite sample cannot establish it.

The old weights agree for an exterior comparison at either cut, because the complete simultaneous exterior distributions agree. They need separate justification for an interior record or an earlier history. The [two-letter test](history_budget.md) lets them change. The [moving preparation](moving_words.md) allows a change of support.

## 2a · Conditional Shannon entropy on one copy

For each positive-weight old word the two component weights for that word also agree, since the two mixtures have different mixing fractions. Write x,y for the conditional laws of the later answers under low and high. With q the conditional law in the positive component,

    y = a x + c q,      a = 2048/4095,      c = 1−a.

For K possible later answers, maximize H(x)−H(y). With x fixed, concavity of H allows q to be a point mass for the upper bound. Let z be the mass there under x and t=c+az under y. Elsewhere the conditional frequencies agree after normalization. Their entropy enters the loss with coefficient c(1−z), so the remaining K−1 answers can be taken uniform. For K>1 the loss is then

    f(z) = h(z) − h(t) + c(1−z) ln(K−1),
    f′(z) = −ln z + c ln((1−z)/(K−1)) + a ln(t/a),

with h the binary entropy. The derivative decreases strictly from positive to negative infinity since a²/t < 1/z. The maximum has f=ln(t/z) by substitution of f′=0. Eliminating z shows that a required loss L>0 needs

    K ≥ 1 + (exp(L)−1)/c · (exp(L)/a)^(a/c).

The bound increases with L. One answer gives zero loss. The same bound on the maximum alphabet applies to the average over old words with fixed frequencies. For the full gains the right side is 16.32878 and 9.54815. The minimum integers **17 and 10** persist after subtracting .00461 nats of reconstruction uncertainty from each gain. Additional slack must be subtracted before using the formula.

**Control.** Give the reader a trivial old word, a discriminator for the two orthogonal sectors and classical splitting. Make the first answer certain on the positive sector. On the negative sector choose the distribution giving x first probability 1/√K and all others equal in the low mixture. This is possible since 1/√K exceeds 1/4096 at both tested sizes. With K=17 and 10 the losses are .94031 and .73268 nats. This verifies that the thresholds can be crossed with supplied apparatus for each pair separately. It assumes no prior sharp exterior reading. It does not establish a joint implementation on the registered guide.

## 2b · What this tells us about the shared geometry

A capacity counted from positive-probability extensions, a Shannon entropy and a physical area answer different questions. Excluding the first choice for these words, or the second for these five later letters, gives no sign for a change of area. The [area implication](exterior_pair.md#2b--what-a-one-bit-bound-would-imply) still needs independent calibration on the same physical region. It can then predict a geometric reading below detector resolution.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.word_support`. From `Lean` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/WordSupport.lean`.
