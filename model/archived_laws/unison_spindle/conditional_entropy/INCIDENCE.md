# What can a receiver count through the stop?

**1 and 2b · The number of odd entering sums determines the
probability ratio of two entire transaction histories.** The
preparation fixes the layout, order and initial loads. At a given
stop length the same count determines the first entropy change
for every redistribution of probability among the possible
transaction histories. This result retains every load transaction.
It concerns a smaller register than the collection of all analogue
measurements, comparison signs and hand answers.

[Design](INCIDENCE_PLAN.md) · [Decoder](incidence.py) ·
[Every sphere](incidence.json) · [Finite identities](Stock.lean)
· [Reproduction](REPLAY.md)

## One sign revealed for each odd sum

Each reached edge has two independent opening errors. The sign of
their difference is a fair bit, independent of the earlier history
and of the other signs on the same write. The [central mean](../../unison_loom/law.py)
is common to both readings. The choice of load outputs uses
only that bit and the entering loads. Links, meters and hand
answers never feed back into the load rule except through those
comparisons. This statement applies to the ordinary unpulsed
law under the ideal independent instrument. No claim of an
infinite random source follows from a pseudorandom seed.

For a complete transaction history $i$, let $B_i$ count the
contacts with odd entering sum. Exactly these contacts have
unequal outgoing loads. Whichever address has the higher
outgoing load reveals the sign. An even sum always divides
equally, even if this repairs a double and vacancy. There
are $M=480T$ contacts in $T$ active writes at L2.

Keep every revealed sign fixed and allow arbitrary signs on
the other $M-B_i$ contacts. In appointment order the entering
loads are the same by induction, so every output is the same.
The end-of-write consensus tests and first agreed stop are
identical. Conversely any sign sequence giving these transactions
has those revealed signs. This proves the multiplicity
$d_i=2^{M-B_i}$. All completions have the same sign probability
$2^{-M}$, including the first write, when differences also
prepare links. Hence the unconditioned probability of this
particular terminating history given the initial preparation
is $2^{-B_i}$. The argument uses no invented draws after
the stop.

### Conditioning on the stop changes the normalization

For the ensemble ending at $T$ let $Z_T$ count the sign
sequences that first stop then. It can be much smaller than
$2^M$. The probability of $i$ conditional on that stop is
$d_i/Z_T$. Consequently the [finite stock](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2222)
is saturated on the joint register of all transactions and
opening signs at the specified stop. Its logarithmic completion
count is $(M-B_i)\log 2$. No estimate of the absolute $Z_T$
is needed for the derivative.

For any differentiable two-sided reweighting on this finite
support, with $\sum_i\dot p_i=0$ at the reference,

$$
 \dot S=-\sum_i\dot p_i\log(d_i/Z_T)
       =\log 2\sum_i\dot p_i B_i,\qquad
 \dot K=-\dot S.
$$

[Lean](Stock.lean) checks the size of the free-sign fibre
after splitting a word into fixed and free bits and the unit
transfer logarithm. The induction gives that split on the
law. The [OPH capacity bound](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean#L95)
then has zero log-probability error for this particular
register. Its area calibration error is unknown.

## What changes if the opening varies too?

[Stig Norland’s fixed-total example](OPENING.md#what-changes-in-the-distribution)
asks this question about a regional opening. For the **entire** sphere
keep the ballot order, opening total and first stop T fixed, with positive
probability. Include the opening in the transaction record. Count each
contact once. If $n_i$ counts singles at the opening and $B_i$ counts
the odd contacts through the stop, the ordinary conditional distribution is

$$
 q_i=5^{n_i}2^{-B_i}/Z.
$$

The opening contributes five for each single. The sign count above
supplies the second factor. Normalizing over the histories that first
stop at T accounts for the different chances of reaching T from each
opening. No record of which of five draws produced a single is required.
For any distribution p on this finite support, expand the relative
entropy using these weights. With $\Delta E=E_p-E_q$ this gives

$$
 S(p)-S(q)=-(\ln 5)\,\Delta E[n]+(\ln 2)\,\Delta E[B]-D(p\Vert q).
$$

At fixed means, the complete load history cannot gain entropy. On any
smooth two-sided reweighting through q preserving both means, the first
change is zero. This also applies when the separate lists fix these means
by fixing each home’s opening frequencies and each contact’s odd frequency.
If the two lists are marginals whose joint record is precisely this history,
their shared information can only increase at fixed marginals. The
[two-pair control](OPENING.md#two-pairs-and-one-shared-bit) realizes a
finite change with this sign by selection.

The regional slope of $2\ln 5$ uses different records. The exterior
is summed out. The load-history bound says nothing by itself about the
entropy of that region, the analogue readings, the hands, or a volume
survey. The [dark-sector calculation](../../../../cosmology/oph_dark_matter_paper.pdf)
also needs a physical reference and the coupling of the same omitted
entropy to the measured stress.

## What the two receivers checked

Across 176 settled Spindle spheres, homes 0 and 319 agree on
18,579 active writes. Read oddness from the lower endpoint's
inputs and separately from the upper endpoint's outputs.
The two agree at all 8,917,920 contacts. Of these, 545,311
reveal a sign and 8,372,609 leave it free in the transaction
register. All 7,393 strict repairs belong to the second class.
The decoder checked every revealed sign against the actual
meter difference. The eight new Loom runs match their Spindle
transactions and therefore have the same count. This statistic
cannot distinguish their clock laws.

**A control for incidence alone.** Before inspecting outcomes,
take every disjoint central and child group in the
[selection](stock.py), now including misses and using every
active write. Call the central odd event a hit. On L2-108093,
when the central sum is even in two-child groups, the two
children disclose zero, one or two signs on 188, 47 and 10
occasions respectively. Thus counting only central hits loses
information already on one history. For an odd central sum
each child has probability one half of being odd given the
entering data. Its two possible incoming loads from the centre
are consecutive. If $b$ denotes the central hit probability
and $c$ the unconditional mean number of odd children on
misses, the expected disclosed count on these groups is
$(1+k/2)b+c$ for $k$ children. The conditional argument
applies to a reached group before learning any later stopping
date. The whole-history formula above works even after
conditioning on that date.

### A variation with no future transactions left out

Use [the same groups](README.md#the-count-in-the-transactions)
on the last active write only. In 109 histories a one-child
group qualifies and in two a two-child group qualifies.
The final load histogram and the entire preceding history
are identical for all local choices. There can be no subsequent
active transaction. After fixing the other transactions,
the same multiplicity factor from all earlier even contacts
cancels. Thus the quiet-weight derivative $-k\log 2$ holds
for this conditional comparison of the entire transaction
register. In an ensemble where this context has probability
$r$ and its weight is held fixed, its contribution to the
unconditional derivative is $-rk\log 2$.

On [L2-108093](../clock_replica/records/L2-108093), at write
34 the last group is 120 with 123, then 120 with 276 and
121 with 123. All three enter with loads $(2,1)$ in address
order. The delivered signs are plus, minus and plus. $B_i=2,985$
and $M-B_i=13,335$. If the first winner had been reversed,
both children would have received equal loads. The predicted
count is 2,983, giving four times as many completions at
the same stop. The latter is a consequence of the rule.
Only the first history was observed. Home 0 receives the
last repair by write 57 and seals at 58. Home 319 receives
it by 55 and seals at 56. The [clock manifest](../clock_replica/manifest.json)
has SHA-256
`e4b24a40652213c479a4c57fe6aeb85832f3a66bed9da608deb9effa0224681c`.

## What a gravity decoder now owes

Suppose a regional interpretation uses precisely this changing
transaction register. If all pairwise redistributions at a common
proper volume are admissible and area averages over records,
stationarity requires

$$
 \eta(A_j-A_i)=-(B_j-B_i)\log 2.
$$

Conversely this equality on all transfers spanning the admitted
fixed-volume changes suffices for first-order balance there.
At unequal volumes a common affine volume term drops out on
volume-preserving transfers. A direct experiment can therefore
hold out the area comparison and use the count as the prediction.
Matching $T$ means matching the number of active labels. It
does not establish proper volume, elapsed cosmic time or the
physical admission of those transfers. The final cut also lacks
the next active loop used in the [earlier area test](PRICE.md).
The next required measurement is an independent range or optical
comparison on that same cut. No physical area has been read here.
