# Could repeated measurements reveal the extra question?

**The entire sequence of recorded bits can agree for charges 0 and 1
and charges ¼ and ¾.** This comparison gives the second reader a private
exchange and an additional magnitude test. It leaves the original
[one-comparison result](README.md) intact. Ask for the original link
values, restrict the apparatus to its first question or observe the extra
booking and the two explanations can be distinguished.

[Exact circuits](repeated.mjs) · [Results](repeated.json) · [Finite transcript proof](Repeated.lean)

## What the observers control

On matched Level 1 preparations at 1 and 3, keep the field parked and
the coin private. Compare all five words, including blank. The caller
can request a link bit, a return bit, a private phase turn or one with
a copy, and the same written-sector exchanges. It can choose later
requests from earlier reported answers. Compare complete external
records of these requests and answers. Both interfaces admit the same external requests. The caller has no record of the
temporary workspace, elapsed time, implementation cost or raw field.
This is an identifiability test, with the initial phase results known
beforehand. It makes no claim that the released compiler accepts a
fractional input.

**Original reader.** The bit on a word is one exactly when the link has
kept its opening value. The registered response puts that bit on
blank and on the two coins with the upper product at the former vacancy.

**Second reader.** On written words save the first change privately,
exchange once, and compare the magnitude of the first change with the
magnitude from the same opening after exchange. Set the bit if the first
is **at most** the second. Undo the exchange and erase the saved change.
Park the blank. Its changes are both zero, so it gets one. The strict
inequality of the [first control](DESIGN.md) gave the other blank bit.
That difference was invisible on the birth but could matter to a caller
using the blank. Here the blank also agrees. Storing and erasing a private
comparison reversibly is an apparatus assumption. A public copy of that
workspace would change the experiment.

For an arbitrary signed parent $d≠0$, let the upper and lower responses
be $td$ and $(1-t)d$. The first change at the former vacancy is the
response of the first arriving product, the second that of its partner.
The other view has the opposite signs. Since
$t^2<(1-t)^2$ exactly when $t<1/2$, the bit agrees on **every** word
for every real $t<1/2$. This includes quarters and opposite-sign pairs.
At equal halves both written orders get one. At three quarters the
two written bits reverse. The comparator is invariant under a common
signed gain. Both magnitudes are needed.

## Why no history of these bits separates the two cases

Identify words by blank, coin, collar and ordered stocks. Their link values
are different. The native material column, its reflection, the load
projector and the exchange permutation are identical in these bases.
So is the link projector by the comparison above. All pointer couplings,
copies, phase gates and resets built from them agree entry by entry.
The full unnormalized update for each possible recorded outcome then
agrees, including with an untouched reference. After any fixed history a
common policy chooses the same next setting. Induction preserves the
update and its trace for every finite transcript, including zero-probability
branches. The [Lean lemma](Repeated.lean) checks this induction and the
quarter flag table. A randomized policy follows by conditioning on its
private randomness when the randomness has the same law.

On both orientations at openings −12, 0 and 12 in twelfths, the replay
compares the two compiled reads with and without reset and the π/4 and
π/2 pointer gates with and without publication. On each matching case
the Collider's [instrument checks](https://github.com/muellerberndt/large-defect-collider/blob/302fcc355616a25ffb8643dbdbe7f60d5a7d4871/docs/LSS/bay-census.js#L233-L275)
also pass on 16 selective matrix units and 64 with a reference qubit.
The diagnostic name “unchanged flux” inside that check refers to agreement
with a code projector. The alternative link physically changed in both
orders. Raw field readings, electric work, propagation and interventions
during the extra query lie outside this equality.

The original writer and the quarter writer therefore support identical
external memory programs in this resource class. A requirement to support
that memory alone cannot force a silent product. The actual one-query
reader distinguishes them. Establishing **why that reader must respond**
on an independently chosen electric coupling is the missing premise.

Run from RER with the same Collider revision and release as the
[primary replay](README.md#replay). The script first verifies its inputs
by running that replay and comparing the receipt.

```sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/original_flag
node "$p/repeated.mjs" ../large-defect-collider | cmp - "$p/repeated.json"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$p/Repeated.lean")
```
