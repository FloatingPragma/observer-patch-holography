# Does the opening balance the generator of the clock?

**The two partners can settle this from three waits.** At 1360241572 and 1360241575 one [ordinary opening](../opening/NOTE.md) leaves the conserved field quadratic unchanged in the mean. With the same stationary price, the generator that advances each free mode through its measured angle costs **0.00534979 to 0.00558985 more per attempt**. For 15 of the 816 colour placements the two changes even have opposite signs.

[Three phases](../opening/PHASE.md) · [Exact replay](work.py) · [Results](readings.json) · [Finite checks](test_work.py) · [Lean inequalities](ClockWork.lean)

Use [the same openings](../opening/readings.json) on release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies contacts. The colour placements, stationary gradient, c5 vacuum, coherent inverses and phase settings are commissioned follow-ups. The [phase inputs](../opening/phases.json) and voltage controls were known. This is a deduction on those records.

## Which work enters the comparison?

In [c2 to c6](../../../../SPEC.md#declared-construction), match one field step to one local record per participating observer. Use the positive mode angle $0<\theta_j\le\pi/3$ per record and quote work per exposure $h=1/3$, with $\kappa=18$. Use the additive oscillator generator, unwrapping each elementary mode on this branch before summing. The one-step unitary alone permits other logarithms. Keep the specified quadratic stationary price and zero extra linear cost on each sector.

A transfer displaces the ground oscillator by a mean occupancy $E_j/\Omega_j$, with $E_j$ its mean excess quadratic work and $\Omega_j=\sin\theta_j/h$. The additive generator prices each quantum at $\theta_j/h$. The factor $f_j=\theta_j/\sin\theta_j$ is the [finite-step clock correction](../../vacuum_release/retarded/cold/region/disk/SUPPORT.md) applied here to a strict repair with a changing gradient. It is different from the [variance of quadratic work](../../../row_02/light_balance/support/fringe/WORK.md) on another opening.

For unwrapped inverse phases $p,q,r$ after one, two and three records, let $W_Q$ be the mean change of $Q/(2\kappa)$ and $W_C$ the mean change of this clock generator. With both branches retained the [one-wait identity](../opening/Fringe.lean) gives

$$
 W_Q=-3p/2,\qquad W_C=W_Q+\delta,\qquad
 \delta=\tfrac12\sum_j E_j(f_j-1).
$$

The factor $1/2$ is the probability of transfer. Put $x_j=\lambda_j/36=\sin^2(\theta_j/2)$. The next two [phase differences](../opening/PHASE.md) give

$$
 \sum_j x_j E_j=\tfrac34(q-2p),\qquad
 \sum_j x_j^2 E_j=\tfrac3{16}(4q-5p-r).
$$

The [area-weighted step](../../../../../../../Lean/Screen/AreaWeightedFaceStep.lean) bounds $0\le x_j\le1/4$. Integration gives $f=\int_0^1[1-x(1-t^2)]^{-1}dt$ by $\arctan\sqrt{x/(1-x)}=\theta/2$. For $y=x(1-t^2)$ the integrand lies between $1+y+y^2$ and $1+y+4y^2/3$. Integrating the three terms gives coefficients $1,2/3$ and $8/15$ to $32/45$. Consequently

$$
 \boxed{\frac{q-2p}{4}+\frac{4q-5p-r}{20}
 \ \le\delta\le\
 \frac{q-2p}{4}+\frac{4q-5p-r}{15}.}
$$

[Lean](ClockWork.lean) checks the pointwise integrand bounds, finite summation given the integrated inequalities, the following rational interval and the exclusion of zero. The integral and the choice of clock branch are separate arguments. Errors bounded by $10^{-5}$ radians on each phase move the lower endpoint by at most $1.25\times10^{-5}$ and the upper by at most $(17/12)10^{-5}$. The integer gap below survives both. This is a sensitivity allowance, with unwrapping and the detector calibration assumed.

## Every exterior and a change of clock rate

For 77348–77458 the balanced phases $0,1/54,29/486$ give

$$
 \frac{13}{2448}<\frac{13}{2430}\le \delta\le
 \frac{163}{29160}<\frac{14}{2448}.
$$

The correction is unchanged for any starting gradient because it depends only on the transverse displacement of the same shift. The [compact dipole](../opening/price.py) has potential differences in multiples of $1/204$, verified at every interior and boundary holder with constant continuation. Thus for **any fixed neutral integer charge assignment** with that stationary gradient and the same single strict shift, $v=m/204$ for some integer $m$. In particular

$$
 W_Q=\frac{(v+3)^2-v^2}{72}=\frac{m+306}{2448}.
$$

No such placement makes $W_C$ zero. This includes every exterior completion retaining the local dipole equations, incident faces and step bound. Among the 816 local triples, 13 give a decrease and 803 an increase in $W_C$. A mixture across different placements could cancel their means. A changed stationary price or an extra source of work would also change the test.

For example, put colours at 1360241573, 1360241574 and 1360241594. Then $W_Q=-12/2448$ and $W_C>0$. Change only the step to $h=1/6$ with the same action, displacements and matching ground covariance. The argument $x$ falls to $x/4$. Convexity of the integrand gives $f(x/4)-1\le(f(x)-1)/4$. Now $W_C<0$. The [tests](test_work.py) also evaluate both clocks by direct diagonalization on two finite completions of each aperture. Those completions check the calculation. The bounds need no assumed exterior eigensystem.

## One reference with a hidden change of work

Use a mixture of the two [voltage controls](../opening/NOTE.md) on 77348. Let L put the colours at 1360241573, 1360241574 and 1360241580. H puts them at 1360241573, 1360241241 and 1360241240. On fresh copies either park the source or service it once. Keep the preparation labels at the source for a separate comparison. For $|t|<1/4$ use

| Fraction of copies | Park | Service |
| --- | ---: | ---: |
| L | $1/4+t$ | $1/4-t$ |
| H | $1/4-t$ | $1/4+t$ |

At all $t$ both backgrounds occur equally often and so do both actions. For receivers comparing **only the radiative modes** and holding neither label, every outcome probability has zero slope. The two initial gradients project to zero on all these modes. The c5 vacuum factors, and on service the same half-weight transfer displaces these modes by the same amount in either background. Tracing out the distinct material alternatives gives the same radiative mixture. The statement holds jointly for all transverse records made with the same instrument over the source-free flight. A receiver sensitive to static charges or able to correlate a pulse with a source label lies outside this restriction.

The two partners can instead compare their [first return phases](../opening/phases.json) separately by background. Multiplying by the service fractions includes both the parked and the attempted copies. The derivative of mean field work at zero is

$$
 \frac{35}{1224}-\left(-\frac{35}{2448}\right)=\frac{35}{816}.
$$

The backgrounds' initial prices cancel, and the **same slope holds for either generator** since $\delta$ cancels. [Lean](ClockWork.lean) checks both identities for every $t$. Comparing a second time with the action assignments reversed flips the work slope. Thus even complete radiative statistics cannot identify this energy variation at one reference. The missing comparison is the correlation of the opening with the voltage.

## What this tests in the Einstein argument

On 38077–38078 the other partners, 1360103518 and 1360103513, give $257/77760\le\delta\le803/233280$. The intervals are disjoint. Even one universal affine calibration $W_C=a W_Q+b$ fails across the two sites. Two distinct starting voltages on either contact force $a=1$. Its offset would have to lie in both intervals.

The [fixed-volume theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) (`saturated_ceiling_on_fixed_volume_path` in the Einstein paper's theorem on a saturated regional bound) applies to a two-sided variation at one reference. **If** this mixture fixes proper volume and the regional entropy derivative equals $\beta$ times the above work slope with $\beta>0$, stationarity predicts $-\eta\dot A=35\beta/816$. A differentiable area rule using only the unlabelled radiative law would give zero and leave residual $35\beta/816$, by `blind_transfer`. A regional entropy inferred solely from that same law would already miss the stress identification. Neither the mixture's proper volume nor its modular identification follows from these phase records. The [regional stress estimate](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RegionalMoments.lean) needs spatial weights and a bound on leakage. A total free field price alone leaves the material contribution, those weights, the proper area normalization and the acceleration unresolved.

From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/catalogue_source/stress
python3 -B "$d/work.py" | diff - "$d/readings.json"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/ClockWork.lean")
~~~
