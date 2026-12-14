# Four matching colours suffice to deliver one letter

**On the uninterrupted A B A release, observer 481 can send any of three letters to the other five holders without a terminal reading at 481.** Four other holders must start with the same colour in the product-word test below. The fifth can start with any known colour. A joint measurement on two neighbours removes the need to know that fifth colour.

[Exact checks on 729 inputs](test_letter_blanks.py) · [Cost of the letter](letter_cost.md) · [Release and archive checks](six_radii.md)

## 2a · What the receivers count

Take the [Level 4 preparation](six_radii.md) for release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is an exact calculation for a follow-up on its six positives with the same exterior and lower charges. Use three orthogonal letters of a common transported colour basis. A blank means the selected colour b. Every holder remains occupied.

    site          0    1    2    3    4    5
    observer    288  291  290  481  483  480
    input         a    b    b    y    b    b

From the agreed release each holder counts three continuing records including waits. A acts on 12 and 34. B acts on 01, 23 and 45. A acts again. Use no intermediate measurements or holds. At count three the receivers read their colours and compare the five answers. Remove one a and three b from the tally. The remaining letter is y, even for y=b or y=a. No run is discarded. If a=b the output at 0 is always b and can be omitted. The comparison requires communication of the reports after detection.

To see why, suppress the common electric phase. Write a contact as αI+βS with S the transported exchange, α=1/(1+i) and β=iα. The first 12 contact fixes the two blanks. B on 01 then acts separately from the path of y until the last 12 contact. On 2,3,4,5 with y distinct from b there are two ways for the marker to end at 3. It stays throughout or moves to 4, waits there and returns. The amplitudes sum to α³+αβ²=0. Thus 3 always finishes blank. For y=b the central group is already all blank. Total colour counts are preserved. With a=b and y distinct the terminal marker probabilities on 1,2,4,5 are 1/8, 1/8, 1/2, 1/4.

## 1 · Which other inputs work?

Fix the same five spectator letters independent of y. Claim zero error for all three letters using only the five terminal sites. The [check](test_letter_blanks.py) examines all 243 fixed words, with three possible inputs each. For each of the seven contacts add the amplitude of each word to itself and i times that amplitude to the exchanged word. Add coincident terms before testing for zero. Omitting the common denominator (1+i)⁷ gives Gaussian integers whose squared norms sum to 128 per input.

* Exactly **nine spectator words** succeed, all (a,b,b,b,b) in site order 0,1,2,4,5. For each other word every pair of letters shares a possible five-colour output. Even restricting the alphabet to two chosen letters fails on those words for this detector.
* For each of the 234 failing words, at least one pair also defeats **every joint detector** on the five terminal holders for the three-letter task. For each y take the vector of amplitudes on the other five sites with the missing output fixed to y. This vector belongs to the support of their reduced preparation since discarding site 3 sums the outer products over its three possible answers. The test finds a nonzero inner product for at least one pair of these vectors. Perfect discrimination would require orthogonal supports. Indeed an effect that is certain on one support and impossible on another must act as identity and zero respectively.

The same check covers the other senders in the [letter comparison](letter_cost.md). For sender 4 the exceptional site is again 0. For either 1 or 2 it is 5. The remaining four spectators must agree in each case.

This minimum concerns fixed known product words in the specified basis. It does not optimize entangled preparations, side records, a different visit sequence or a restricted source distribution.

## 2a · If 288's starting letter is unknown

With ordinary terminal colour readings any unrestricted spectator spoils universal decoding. For sites 1,2,4,5 this follows from the fixed-word test. For site 0 swapping distinct initial a and y can give the same terminal report. For example with b=0, inputs 200100 and 100200 can both give 021000, each with probability 1/16. The receivers cannot tell which letter came from 481.

A local change to the detector suffices. At 291 and 290 measure the three effects

    U₁₂ (I ⊗ |k⟩⟨k|) U₁₂†,     k = 0,1,2,

where U₁₂ is the final half exchange. This supplied joint measurement is equivalent to undoing just that exchange and reading site 2. Keep the ordinary colours at 483 and 480. The three reports have tally b,b,y. Before the final 12 exchange the unknown input at 0 has acted only within 01. The argument therefore also allows arbitrary input at 0 independent of the other sites. The test applies the inverse to the actual seven-gate outputs. The joint measurement would need its own implementation and timing as an instrument. All three physical release counts remain unchanged.

## Controls and scope

With five blanks and a distinct y, stopping at count two leaves probability 1/4 of all blank reports at the five receivers. Changing every contact to (3I+4iS)/(3+4i) preserves the alphabet, routing and colour symmetry but leaves that probability 441/15625 at count three. Both cases overlap the certain all-blank outcome for y=b. Precise phases and preparation matter. The zero error result is for the ideal detector. Its inputs include the common colour basis, known blanks and a sender loaded with y. It does not establish that the observers have spare blanks, can copy an unknown quantum input or can restore the prior source after reading it.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_letter_blanks"
~~~
