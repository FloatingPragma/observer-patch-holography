# A positive core and a negative outer shell from flat initial charges

**OW-14 · 2a.** In this fresh v5 preparation the neutral nine begins
with zero mean charge at **every** holder. After free release the five
inner holders read positive and all four outer holders read negative.
The positive nine stays positive at every holder in the same delayed
test. A charge profile and a relative excitation cost can be compared
together. The isolated rest-mass order remains open.

[Computation](uniform.py) · [Receipt](uniform.json) ·
[Controls](test_uniform.py) · [Registered dynamics](../../SPEC.md#release-and-detection)

## Which holders and which clock?

**2b.** Use the [seven World readings](../world/README.md) at the
[ten guide homes](../baryons/GUIDE.md), Level 202 job
`20261216-v5-r13952-02`, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
All seven receivers locate the earliest of the nine at 1557804352.
Their opening count differences give the same [contact radii](../world/RULER.md)
4,3,2,1,0,1,2,3,4. A separate charged pilot checks that calibration.
The profile uses contact distance. It needs no absolute time or
conversion to a three-dimensional proper radius.

Keep the [occupied arrangement](README.md) with two of each stock
1–5. Park a 4 at seat 9 on N, a 5 on P. Choose uniformly among the 252
layouts of six positives and the remaining 4s and 5s. In **each** layout
put the positive ranks 123 and 456 in separate antisymmetric colour
triples. Set each rightward field to the cumulative charge in thirds.
Every term gives the same all-single primary tape. Hold the exterior at
zero, withhold faces and the 1–6 shortcut, and keep word and link
coherent on release. These preparations, isolation and matched copies
are supplied. No stationary vector or measured charge target selects a
layout. The N and P totals of 0 and +1 follow from the inventory.

After activation count the repeating layers (6,2), (7,1,5), (4,0), (3)
by left seat, including local waits. At **any** base count append a
number of whole sweeps given by the sum of twelve independent uniform
draws on 0 through 262143. Draw once per fresh copy independently of
all charges and outcomes. Read each holder's signed charge at the stop,
equivalently the difference of its two cut fields divided by three.
Use every attempt.

## Predicted terminal means in units of e

| Preparation | Centre | Shell 1 | Shell 2 | Shell 3 | Shell 4 |
|---|---:|---:|---:|---:|---:|
| N | .012156 | .021165 | .012013 | −.005044 | −.040291 |
| P | .119230 | .235928 | .227899 | .216326 | .200617 |
| N with coherent layouts | −.007191 | −.018173 | −.011440 | −.004555 | .041359 |

These are predictions from the diagonal part of the sweep, with
finite-delay error below .00013 per site, .00026 per two-site shell.
The smallest N site magnitude exceeds .0025 before that allowance.
Even .001 further absolute error per site preserves every sign.
Every proper enclosed N sum is positive. By summation by parts any
strictly increasing radial weight therefore gives a negative signed
moment. This includes squared radius under every order-preserving change
of radial units. In a direct check **without** random delay, the five
shell signs hold at every tested count from 27 through 128 inclusive.
That interval was identified in analysis. The delayed guarantee covers
every base count, with no claim of stationarity at individual stops.

**Three ways to break the inference.**

1. Copy the layout after every layer. The two orders of an unlike
   contact have equal reversal probabilities. Equal-charge colour turns
   preserve that layout. Each layer thus gives a doubly stochastic
   layout transition, even with correlations between colours. The tests
   check each output block's squared amplitude is scalar on the input
   colours. Uniform layouts stay uniform and the N signal vanishes.
2. Randomize the two triples over all ten partitions in each layout.
   The ten projectors sum to twice the five-dimensional identity.
   This makes the entire sector maximally mixed, also giving no N
   profile. On a mixture with fraction f of this control, seats 0 and
   1 report the same positive colour at launch with probability f/12.
   They are both positive on 5/12 of copies. On the mixed control the
   first two ranks are in different triples on 3/5 of those, agreeing
   with probability 1/3 then. Hence that one launch rate predicts the
   N table multiplied by 1−f, conditional on this source family.
3. Replace the layout lottery by equal positive amplitudes with the same
   ordered triples. Every initial sharp word and link distribution
   agrees, including the zero equality rate. The delayed rim and centre
   reverse. A sharp launch histogram alone cannot certify the source.

## What orders on the same copies?

On separately stopped trials use the [four-layer price](../baryons/SPLIT_COST.md)
in radians per sweep. Immediately before each visit layer sum the nine
squared link readings divided by 108 and π/2 per odd answer on each
active flux-dressed swap. Include the parked link and supply the joint
odd analyser. Compare to the mixed control within each arm.

| Arm | Prepared | Mixed | Excess | Coherent control |
|---|---:|---:|---:|---:|
| N | 8.848631 | 8.113733 | .734898 | 7.294580 |
| P | 9.210900 | 8.669288 | .541612 | 7.998828 |

The N excess exceeds the P excess by **.193286**. The raw totals order
the other way. Using the coherent control instead of the mixed one for
both arms gives a positive difference of .34198. Every common convex
combination of these two references therefore preserves this sign.
The finite-delay allowance is .004 per price, so even .01 additional
error on each of four prices preserves the inequality. Any common offset
within an arm, including an arbitrary price per stock, cancels from its
excess. Neither control is an independent vacuum for a free baryon.
The [charged companion ambiguity](../baryons/REACTION.md) survives for
the rest energies. The colour preparation itself starts split.

## Finite bound and replay

The [v5 embedding](../row_13/README.md) checks each swap, price and
primary column. For each 1,260-dimensional sweep use the
[residual disks](../baryons/END_WATCH.md#finite-calibration-and-limits)
including the same numerical assembly allowances. Distinct exact
phases have chord above .0000239. The root sum of squared column
error bounds is below .00002. A random delay multiplies off-diagonal
entries by the twelfth power of a geometric mean, bounded in modulus
by (2/(262144 × .0000239))¹². The input Frobenius norm is at most one,
so multiplying that bound by √1260 controls trace norm. Subsequent
undisturbed motion preserves it. For the diagonal prediction, rotating
to and from the computed phase frame costs at most four times .00002
in trace norm by the triangle inequality. Allow another 10⁻⁷ for
arithmetic. The total is below .000121. Each cut is changed once per
sweep, so its diagonal-ensemble law returns at that visit. This makes
every site mean independent of offset. The four generators together
have norm sum below 32 by the six-unit cut bound, giving the price
allowance above. These are numerical bounds under the stated residual
assumptions. The receipt stores values in hundred-millionths.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
python -B -m "$p.uniform"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_uniform"
~~~
