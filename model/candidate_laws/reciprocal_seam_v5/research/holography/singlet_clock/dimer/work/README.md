# Can the exchange signs tell the charge and the date?

**2a · Yes on the alternating preparation.** Give the
sender a detector that says only whether a home carries
charge. Do not tell it the amount, the sign or the number
of times the contacts have served. Add the before and
after frequencies of a minus reply in a whole-exchange
test. These readings distinguish the charges −3 and +1 in
thirds and recover the return count in all 32 alternating
trials. The two neutral clocks agree on both lines.
The reconstruction uses very large simulated samples.

The same reader leaves ties on the deposited Level 202
fields. A uniform zero reference admits a timing ambiguity
even at perfect resolution. The inference identifies a
charge of the supplied carrier, conditional on one charged
mark. It does not identify a species, convert matched
counts to proper time or assign the work of the electric
links to a rest energy.

[Plan](../WORK_PLAN.md) · [Meters](meters.py)
· [Counts](meters.json) · [Inverse](inverse.py)
· [Held records](held.json) · [Comparison](check.py)
· [Checks](test_work.py)

## Observer questions

Use the [registered paths](../README.md#what-is-supplied),
the [same eight and 89 additional contacts](../TREES.md#what-changes-in-the-experiment)
and the two [current inputs](../FINITE.md#where-the-two-readings-go).
The linked records give the two archive digests. The inputs
list every home and each parent by seat. Release from the
first eight or 40 seats. Both slopes, two signs, two stops
and four trees give 32 trials per field. The positive
control substitutes single 1 for single 5 and uses its
corresponding electric readings. The other homes contain
neutral singles except for one vacancy. These are fresh
simulated preparations after primary using the
[Collider table](../columns.json).

Orient each contact $e$ from the first end of the line
toward its descendants. Record the reference link $f_e$
with the carrier at the root. Before release on each
experimental preparation, record how often the charge lies
beyond each cut. The final binary questions for the inverse
cover only the first seven or 39 path cuts. These can be
answered by the sender alone, asking whether all its
homes upstream of the cut are neutral, including their
attached leaves. The far panel starts at seat 8 or 48.

Each contact has an additional instrument, the whole-exchange
sign of the [work reading](../../../../../SPEC.md#release-and-detection).
On one bank of copies read it immediately before a uniformly
chosen service of this contact. On another bank read it
immediately after. Pool the signs without recording the
chosen indices for the inverse. A copy ends with its
question. The apparatus can select services on replays
using the original local appointment records. The inverse
has no access to the length of the list of appointments.
Uniform sampling, matching stops across copies, the lack
of earlier reports on each release, and the sign meter's
action on the associated electric links are assumptions.

## How a cut carries a clock reading

Let $q$ denote the unknown nonzero integral charge in thirds,
$d=-q$, and $P_e$ the probability of finding it in the
child subtree. The link reads $f_e+d$ in that subtree
and $f_e$ otherwise, by the charge account on a tree.
Thus its expected work in the law's units changes by

$$
\Delta F_e=\frac{d(d+2f_e)}{18}\,\Delta P_e .
$$

This relation holds for coherent superpositions because
both questions are diagonal in the sharp records.
For a matching that contains $e$, the part
$E_e^2/18+(3\pi/2)(I-S_e)$ of six times the generator
commutes with all the other terms. Other active contacts
are disjoint, and swapping at $e$ changes no other link.
Therefore this part is conserved during that visit.
Between visits $E_e$ is unchanged. The exchange term
has mean $3\pi$ times the probability of the minus sign.
This remains true with a vacancy, including exchanges
in which the carrier stays elsewhere.

Let $b_e$ be the pooled minus frequency **before minus
after** in the limit of exact readings. For $T$ complete
lists, summing the conserved contributions gives

$$
d(d+2f_e)\Delta P_e=54\pi T b_e .
$$

It is the same $T$ for each contact by the matching rule.
The generator changes between matchings. The net field work
equals the sum of exchange drops across the active visits.
A conserved energy for arbitrary switches is unnecessary.

Where $\Delta P_e$ is resolved, $b_e/\Delta P_e$ is affine
in $f_e$. At two distinct reference values its intercept
divided by its slope gives $d/2$. Its slope then fixes $T$.
At $f_e=0$ only $d^2/T$ enters. Opposite signs and some
rescalings of charge and time remain equivalent on this
reader. For example $|d|=1,T=5$ and $|d|=3,T=45$ give
the same ratio. A cut with $d=-2f_e$ has no price contrast
and cannot locate the carrier by this method.

## Finite counts and held prediction

The reader admits every nonzero integer $q$ and
$1\le T\le360$. Let $e_0$ bound each binary frequency
error. Use a resolved cut to bound the integer search by

$$
|d+f_e|^2\le f_e^2+
\frac{54\pi\cdot360(|\widehat b_e|+2e_0)}
{|\widehat{\Delta P_e}|-2e_0}.
$$

With no resolved change the reader returns unresolved.
For each remaining charge intersect the date intervals
on all sender cuts. Retain the candidate whenever the two
sides of the cut equation overlap after widening each
difference by $2e_0$. This test can retain extra candidates.
In particular it imposes no motion model on the input.
It does not use either prepared charge as a search bound.

| Reference | Unique trials | Trials with ties | Empty sets |
|---|---:|---:|---:|
| Alternating | 32 | 0 | 0 |
| Deposited | 16 | 16 | 0 |
| Zero | 0 | 32 | 0 |
| Electric term removed, priced hypothesis | 0 | 0 | 32 |

The 16 unique deposited cases use Level 4. On Level 202
all sender path cuts have zero reference. The removed
control keeps the exchange and the initial marks, with
zero reference and no price. It falsifies the priced
inference on the observed motions.

Transfer the alternating estimate of $(q,T)$ to matched
copies at all three priced settings. Supply no final home
reports to the location calculation. On each edge infer

$$
P_e(T)=P_e(0)+54\pi T b_e/[d(d+2f_e)] .
$$

For a home subtract its outgoing probabilities from its
incoming probability, using one at the root. Sum the
absolute errors for all incident cuts, each bounded by
$e_0+108\pi T e_0/|d(d+2f_e)|$. Keep the signed estimates
without clipping. All **7,800** independent home frequencies
agree within the combined errors. Of these, 3,960 are in
the far panel, outside the sender questions. The largest
far discrepancy is below .00027. Across all homes the
largest discrepancy is below .000361, with largest combined
allowance below .006. Applying the same transfer to the
price-removed control fails at 1,771 of 2,600 homes.

The signs also predict the change of total field work as
$3\pi T\sum_e b_e$. On separate copies at launch and stop
sum the squared links. Subtract the minimum over placements
and divide by the span. Answer yes with that probability.
A zero span always gives zero change. Multiply the difference
of frequencies by the span over 18. The span belongs to
this held instrument alone. All 96 priced comparisons agree,
with discrepancies below .000063 and combined allowances
below .021. For the first negative launch on the 96-home
line at 60 lists with deposited links the signs give
−.38972 and the links −.38968. A negative value means
the links return work. The reading measures a change
relative to the launch. The carrier's energy remains open.

## Cost and scope

Each of 44,416 work and charge questions uses a grouped
binomial draw at $N=2^{50}$ with probabilities rounded to
eight decimals. These are simulated counts generated from
calculated probabilities. The calculation does not execute
that many individual releases. The simultaneous sampling
allowance per frequency is
$\sqrt{\log(2\cdot200000/.01)/(2N)}+10^{-8}$, below
$9.82\,10^{-8}$, by Hoeffding and a union bound. The last
term allows for numerical rounding. The uncertainty refers
to the stated sampling model. On the paths the separate
[neutral banks](../FINITE.md#two-neutral-clocks) use their
own published resolution and domain. The two clock records
per line are reused across the matched cases at a given
stop. A tree with added side contacts has different
timing and does not inherit the path's neutral reading.

As a sensitivity check, keep the same rates and widen
the intervals to those for smaller banks. With $2^{24}$
copies no alternating case is unique. At $2^{32}$ ten
are unique, at $2^{40}$ twenty-two, and at $2^{48}$ all
32. These are resolution tests on the same estimates.
They give no success frequency for a new small experiment.

In the [replay environment](../README.md#reproduce) use
```sh
python -m "$m.guides"
python -m "$m.work.meters"
python -m "$m.work.check"
```
