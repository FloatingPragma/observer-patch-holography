# One sweep changes what a coincidence can measure

**At sweep 360 no nonnegative score of the full joint position report gives
the price for two real taps. At 361 a single coincidence suffices for every
real combination of those taps.** The same later report also gives the
finite [area-loss target](arm_budget.md) with nonnegative weights.

[Exact turns and independent sign checks](test_positive_counts.py) ·
[Separate teams](arm_action.md) · [Preparation control](silent_pair.md)

## 2a · What E and D count

Use the [signed launch](mark_limit.md), real primitive g supported at
360 and 362, N=960 sweeps per label unit, two continuing writes per sweep.
Keep the same blank collar, tap origin and matched copies as in
[single stop](single_stop.md). No earlier report on either path. At the
appointment each team locates colour 2 or reports blank. Use **joint**
frequencies on all trials divided by the blank probability p at unit
load. Blanks score zero.

Put x=√π g₃₆₀ and y=√π g₃₆₂. At 361 require the E mark on 1542 or 1543.
Sort the simultaneous D report into three bins.

| Rate after blank division | D holders | Matrix on (x,y), multiplied by 64 |
|---|---|---|
| A | 1542,1545 | (8,−12 / −12,20) |
| B | 1543,1544 | (16,0 / 0,4) |
| C | 1540,1547 | (0,0 / 0,4) |

The slash separates rows. The matrices come from one forward sweep of
the first [tap product](../row_28/guide_current.md) and one inverse sweep
of the second, with each registered turn `(I+i Swap)/(1+i)`. The inverse
specifies launch amplitudes. It never runs on the observer clock.

For weights a,b,c on the three squared centred differences at 359,361,363,
direct multiplication gives

    [a x² + b(x−y)² + c y²]/4 = (4b/3) A + (a+b/3) B + (4c−a−3b) C.

Unit weights give **M/N=4(A+B)/3**. E and D need only compare whether
both marks lie inside their respective original taps. For W(r)/N use
a,b,c equal to w at s=1/2+(−1,1,3)/N, with q=√(1−r²) and

    w(s)=[s−q(s²+1/4)]/(2r).

All three coefficients are positive on 1/4≤r≤1/2 since w is positive
and increasing in s here. A uniform absolute error ε per raw bin costs
at most the sum of the coefficients times ε/p before blank uncertainty.
No finite sampling precision is assumed.

## Why the earlier count fails

Compare (x,y)=(1,±1)/√2. Their occupied weights are 7/8 and 9/8, so
p is 8/15 or 8/17. At 360, on the original E tap the second column divided
by the first is (1+i)/4. The four D ratios are ((−1+i)/2,0,0,(−1+i)/2).
Off those taps only the second column can contribute. Thus after blank
division every individual pair rate is identical or in the ratio 9 to 25
on plus versus minus. Any fixed nonnegative score obeys 9P₋≤25P₊.

The desired answers are U₊=(a+c)/8, U₋=U₊+b/2. Their ratio U₋/U₊ is
three for price and larger for W by strict concavity in s. The smallest
worst absolute error on the two challenges is

    (9U₋−25U₊)/34.

Indeed the ratio inequality gives this lower bound. The A event at 360
has rates 9/64 and 25/64, so weighting it by 64(U₊+U₋)/34 attains it.
The error is 1/68 for M/N and exceeds .000468 for W(1/4)/N.

**Coherent control.** A supplied joint projection apparatus could work
even at 360. Let V have the two tap-product columns, G=V†V with unit
diagonal and off-diagonal −1/8. For the target quadratic matrix Q above
use effect V G⁻¹ Q G⁻¹ V†. It gives Q upon compression. For price its
nonzero eigenvalues are 2/7 and 2/3. For W the effect is bounded by the
price effect since 0≤w≤r/(8q)<1. This also illustrates why the early
failure applies only to the declared position scores.

## 2b · Ordering a score is weaker than surveying area

A positive loss test adds a premise. It requires every outcome's area
answer to be at most the blank value r². An ordered answer in [0,1] can
instead increase on some outcomes. Signed shifts, nonlinear inference
and changes of appointment evade the obstruction.

For example at 361 take answer r²−l(r), where l is the indicated A,B,C
coefficient for W, zero otherwise. On the full band the first two
coefficients are at most r/(6q)<r². The third is
4(c−b)+(b−a)≤20/N<r² since ∂w/∂s≤2. Also

    ∂w/∂r = s/[2q(1+q)] + (s−1/2)²/(2qr²)

lies between .12 and .16 for these dates. Thus each l′<.22<2r.
The answers are bounded and ordered on each trial. At drive t the
occupied probabilities are multiplied from the unnormalized columns
by t/(1+t‖V(x,y)‖²), so the mean loss slope is W/N. This deliberately
implements the prescribed target with η=N on the two-tap family.
A proper-area interpretation, physical scale and Newton coupling remain
independent of this construction.

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_positive_counts
~~~
