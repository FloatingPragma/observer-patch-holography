# Can observer 0 separate a hidden field from a changed price?

**2a · Yes, on matched sharp preparations.** With one kind of charged
tag, doubling the price can exactly imitate changing the starting field.
Change the background singles from label 1 to 4, keep the tag 5, and
repeat. Together with a colour calibration, this lets observer 0
recover **both** action coefficients and the signed field on each link.
Swapping the roles of 1 and 5 then tests a fourth return that was left
out of the inverse.

The neutral calibration requires a colour detector at observer 0.
Labels 2 and 1 have identical charges and loads. Electric and load
reports alone cannot distinguish them.

[Reader](hidden_price.py) · [Probabilities](hidden_price.json) ·
[Controls and resolution](test_hidden_price.py)

## Which observations agree?

Use the [15-home opening](../world/ELIGIBILITY.md) on Level 202, job
`20261216-v5-r13952-02`, seed 2026120202, shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [seven-receiver check](../world/frames.py) identifies the homes.
Observer 0 is C, 1597151118. The [independent echo survey](../echo/README.md)
locates the other three homes on each path at one, two and three extra
sender visits. Eight isolated shortest outward paths cover all 16
contacts. This is minimal among such paths from C since each can end
on only one of the eight outer edges.

Transplant each opening's three outward electric readings to a fresh
[tree follow-up](../../SPEC.md#release-and-detection). The 432 possible
sharp opening words give 34 distinct path and field combinations.
`profiles` counts words giving that triple, without weighting their
probabilities. Three additional field controls have count zero.
No cyclic release is assumed. Each copy has fixed exterior and all
singles, so the primary records equal loads and leaves the stocks and
links untouched. The stocks, isolation, matched copies, local readings
and their work supply are apparatus. The reader is blind to the initial
field. Its reproducibility across stock settings is essential. Averaging
a mixture of unknown words before inversion is outside the test.

Let $j$ be background charge minus tag charge in declared thirds.
C starts with the tag and asks only whether it is home. For $(\text{tag},
\text{background})=(2,1),(5,4),(5,1)$, giving $j=0,3,4$, use the
[first six return questions](return_kernel.md#the-observer-comparison)
through three visits. A recorded miss preserves coherence away from C.
Every frequency includes all attempts. The held $(1,5)$ preparation
has $j=-4$ and no checks before visit four. These are simulated
follow-ups. The return measurements determine both price coefficients
within the assumed generator family.

## Derivation on one link

The [Gram determinant inverse](return_kernel.md#eliminate-the-unobserved-homes)
gives each individual hop probability $p_j$ from the six frequencies.
It applies to both possible orders of the three consecutive layers
and both orders of the two layers when the outer links fire together.
Reversing the order by taking the adjoint conjugates the Gram matrix
and preserves all block hop magnitudes.

Allow separate positive $g,χ$ per link, stable across settings. In the
[release action](README.md#action-fixed-by-the-registered-contacts)
the forward move changes the field from $E$ to $E+j$. The diagonal
jump is $χj(2E+j)$ and the two-order exchange has off-diagonal $-g$.
Removing the scalar leaves a block squaring to $w_j^2I$, hence

$$
 p_j=g^2(\sin w_j/w_j)^2,\qquad
 w_j^2=g^2+j^2χ^2(E+j/2)^2.
$$

Take the short $0<g<π/2$ branch, so $g=\arcsin\sqrt{p_0}$. Each
$p_j>(g/π)^2$ for $j=3,4$, excluding all $w_j\ge π$. The decreasing
sinc on this first lobe gives $u_j=\sqrt{w_j^2-g^2}/j=χ|E+j/2|$.
No allowed integer lies strictly between $-2$ and $-3/2$. Therefore

$$
 σ=2(u_4-u_3),\qquad χ=|σ|,\qquad E=u_4/σ-2.
$$

This includes $E=-2$, where $u_4=0$. The inversion needs no finite menu
of fields. A single nonzero deficit cannot generally do this even with
every return history. At $j=4$, $(E,χ)=(14,1/108)$ and $(6,2/108)$
have the same signed jump. They differ by a scalar in the generator,
invisible at every stop. At $j=3$ their hop probabilities are **0.468567
and 0.470514**. The extra charged setting resolves the ambiguity.
As a sensitivity control, a counterfactual action at $(6,6,6)$ doubles
only the last price. The same inverse still reads three sixes and
recovers the doubled $χ/g$ within $10^{-5}$ on the third link.
If the field may change with the setting, $χ'=χ/3, E'_j=3E+j$ instead
preserves every signed jump for every probe.

## A held check on the action

For a tag at any home, sum the inferred signed jumps along the path
from C. This gives its diagonal price up to a common phase. Evolve the
two-order blocks with this price on every layer, including waits.
For comparison, charge only active links. That prescription gives
the same individual hop probabilities but can already change the
interference terms in the input histories.

| C through 1119 and 1117 to 1114, fields outward | Predicted fourth hit | Simulated | Active only |
|---|---:|---:|---:|
| 6, 6, 6 | .257406 | .257406 | .007331 |
| 6, 6, 14 | .353334 | .353334 | .008241 |

On all 37 cases the held minus-four hit agrees within $10^{-9}$ and
differs from active-only by more than .00124. The 128-bit interval
test allows $10^{-9}$ absolute error in each printed input frequency.
Every recovered field is unique. Independently on each link,

$$
 |g-π/4|<1.8\,10^{-7},\quad
 |χ-1/108|<1.03\,10^{-5},\quad
 |χ/g-1/(27π)|<1.32\,10^{-5}.
$$

For $L$ layers per list the movement of either fourth probability
from the registered coefficients is bounded by
$4\sum_e(|δg_e|+2L|2E_e-4||δχ_e|)$.
Subtract scalar phases. A swap has norm one, and the centred indicator
of having crossed a link has norm one half. Integrating the generator
difference and summing over layers bounds the vector shift, which
bounds the change of any hit probability. The resulting budget is below
.00181 and below one fifth of the control gap **in each case**.
These are sufficient resolutions around calculated rates. No finite
trial precision is presumed.

For comparison with [opening contact 11](../world/ELIGIBILITY.md),
select contacts $[3,4,11]$ through 1113 and 790 to 796. The 110
profiles yielding $[0,-3,0]$ outward have $E_4=+3$ in catalogue
orientation and $E_{11}=0$. At this last field reversing deficit
$+3$ to $-3$ keeps the active transmission fixed. Transferring it to
a separate sharp 45 contact assumes the same comparison and does
not predict how often the opening supplies those stocks.

**2b and OW-23.** A common exposure factor in both terms cancels in
$χ/g$. A departure of that ratio beyond the bounds at a tested receiver
range would be detectable under the stated calibration. The result
agrees with a constant declared action on links at all three ranges.
Every individual link still spans one contact. Physical probe scale,
a charged threshold and running with resolution remain open.

From the repository root run
`python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.action.hidden_price`
and
`python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/action`.
