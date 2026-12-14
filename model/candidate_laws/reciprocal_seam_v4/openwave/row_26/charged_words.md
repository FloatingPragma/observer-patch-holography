# Can one owner weigh a charged contact from its letters?

**Yes. A terminal reading at one of three delays recovers the mean generator for every input on this pair.** The complementary edge count then cancels the bulk entropy slope exactly at the uniform reference. The gain per radian changes by a factor of **6.99** on the next bridge. Reading a letter before the exchange can lose the entire contrast.

[Follow-up](charged_words.py) · [All frequencies](charged_words.json) · [Independent checks](test_charged_words.py) · [Three-colour instruments](contact_words.md)

## 2a · A charged trial with two readout orders

Use the [Level 4 preparation](charged_transport.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Put a vacancy at 483, transferring its colour to 482 and changing the 483→482 reading from 6 to 5. Release **one bridge at a time** against the same held surroundings. Write CV for the first owner holding the colour and 483 the vacancy, VC for the reverse with its field write. Orient each comparison so CV has the higher electric price.

| First owner | Field CV, VC | Sharp transfer at one | First owner's colour probability at one, plus / minus | First bulk slope per radian |
|---|---|---:|---:|---:|
| 481 | 4, 3 | .49981734 | .48223072 / .51795194 | .02880980 |
| 480 | 1, 0 | .49999627 | .49744943 / .50255429 | .00412255 |

These are simulated trials on verified contacts. Each holder counts matched comparisons from release. Use a common colour chart, fresh copies and all outcomes. Take the colour uniformly from the three choices and forget that preparation label. For each colour supply

    (√3 |CV⟩ + z |VC⟩)/2,    z = +1, −1 or i.

* **Read first.** Record the first owner's letter x, then which owner has x after one visit. Both is impossible here. Each of four x values has probability 1/4. Given x, the first and second probabilities are 1−T,T with T the sharp transfer in the table. These eight word probabilities are identical for every z. They maximize this word entropy on the stated sector at ln 4 + H_binary(T), strictly below ln 8. The first read removes the coherence between CV and VC. A later delay cannot restore the lost sign.
* **Read only at the stop.** Each observer reports its own letter on that copy. With no earlier mark the plus and minus rates already differ at one count. On separate copies measure the odd exchange sign including the link, and the electric square. The [action](../../SPEC.md#the-local-comparison) is the square divided by 108 plus π/2 times the odd probability. Minus exceeds plus by √3 π/4 = 1.36035 radians per visit on either bridge. The i launch has the midpoint price. Its one-count hit rate differs from the mean of the other two, so one such rate cannot weigh arbitrary mixtures.

## Recover the same action without a joint sign port

Put g = π/4, d = (E_CV²−E_VC²)/216, μ = g + (E_CV²+E_VC²)/216, w² = g²+d². In each colour block H = μI + dZ − gX, with Z positive on CV and X the complete exchange. Omit only the common held exterior.

Take sharp transfer rates T₁,T₂ at counts one and two. With C = T₂/(2T₁)−1 = cos(2w), use the [three-delay probabilities](entropy.md) (1,−2C,1)/(2−2C) at stops 0,1,2. They are positive here. Write a for the averaged probability that the first owner finds a colour. Then

    a = 1/2 + d (⟨H⟩−μ)/(2w²).

Indeed the lottery kills the two oscillatory components by 1−2C exp(2iw)+exp(4iw)=0. The projection of Z onto the remaining rotation axis is d(H−μI)/w². The effect is identical in all three colour blocks, including on inputs coherent across colours. At zero detuning the response disappears. The denominator matters.

The receipt uses the registered g and electric units. Absolute hit errors .0001 give action errors below .00382 and .02665 radians with exact timing weights. Errors of .000001 in each transfer rate add less than .0000031 to the hit error through the lottery, giving total errors below .004 and .028. This measures a local release generator. It includes no rest offset or conversion to seconds.

## The conditional entropy balance and its limit

Use a common rule on the allowed inventory, uniform over the six ordered words. Keep just the first letter in bulk. Its edge has three completions when it is vacant and one otherwise. For any first-letter law P,

    H(P) + (1−a) ln 3 = ln 6 − D(P || (1/2,1/6,1/6,1/6)).

At I/6 the six terminal words are equiprobable at every delay. Hence δH_bulk = ln 3 δa and the edge score cancels it. One may condition on the stop before averaging the slopes, or forget it in the register. The reference probabilities are the same at each stop. For finite, time-resolved entropy changes use the identity separately per stop.

**No alternative delay lottery repairs the gain on this instrument.** Any normalized lottery leaves the component along H−μI unchanged. If the first-letter slope depends only on mean H for every tangent at I/6, its gain must therefore be d ln 3/(2w²). Keeping 483's letter reverses its sign. For the three-colour contact at uniform product the corresponding gain is ln 2/(8g) = .110318. This comparison changes the inventory and the allowed completions. Under [G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L288) the same physical coupling would need an independent conversion of these local responses, including a justified common vacuum and region convention. The raw word counts alone cannot supply it. The test establishes neither a proper area nor unequal gravitational couplings.

## Why three colours are special only for the short temporal word

For D equipriced letters and uniform product, the three temporal answers for each x have probabilities 1, (D−1)/2, (D−1)/2 divided by D². They are uniform only at D=3. For any odd D one can also retain which pair of the other letters contains the other value on an unequal outcome, using a fixed partition for each x. All D² refined words then have the same probability. The coarse repeat and change have (D+1)/2 and (D−1)/2 completions.

Assume a common random basis with the Haar second moment. The averaged initial equality effect is 2P_even/(D+1), so the change rate is (D−1+2p)/(2(D+1)) for initial odd rate p. At uniform product the coarse slope is ln[(D+1)/(D−1)] δp/(D+1). The same formula follows from a single terminal pair reading by retaining the first letter and whether the second is among the next (D−1)/2 letters in cyclic order. This gives an alphabet comparison. It introduces no extra v4 colours or rotations across unequal charges.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.charged_words"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charged_words"
~~~
