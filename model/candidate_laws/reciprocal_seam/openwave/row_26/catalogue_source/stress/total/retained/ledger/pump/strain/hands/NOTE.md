# A local time reference for the pressure measurement

**Two phase stamps suffice to remove a change in the length of the comparison interval from the [two-wait test](../NOTE.md).** The correction prices pressure relative to the energy of a bridge clock. The clock is on the same assembly, and the observers can measure the correction without knowing the absolute angle of either analyser. A real spatial dilation and the physical stability of that energy standard are distinct tests.

[Reader](read.py) · [Readings](readings.json) · [Independent phase and drift tests](test_hands.py) · [Finite identities](Hands.lean) · [Transfer](../../NOTE.md)

## Keep the mode and change the reference

Use the archived contacts from **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1360240000 to short names. This is a simulated preparation. Keep the double, vacancy and exterior star of the powered assembly. Put the three colours at 1242, 1573 and 1592. This fourth placement serves the pressure measurement only. The replay checks both stationary gradient completions, the unit turns for all seven circuits and their orthogonality to the gradient. The common gradient cancels in the measured differences. On the pressure ticket $(57,-19)$ the first two signed electric means remain $-38,-152/3$.

Two disjoint clocks occupy **1242 toward 1243**, the leaf, and **1592 toward 1544**, the exit. Both have a colour facing an upper stock. Neither seam belongs to a circulation. Under the declared c4 factorization a single coherent half exchange followed by free propagation gives a relative phase per interval
$$ -g\left[(e-1)^2-e^2\right]+a, \qquad g=h/(2\kappa), $$
where $a$ allows a common linear term for a fixed contact. The initial readings $e$ are respectively 1 and 0, so for $a=0$ the two rates are $+1/108$ and $-1/108$ radians. Splitting the two clocks changes no voltage in the oscillator. Use [order parity](../../../../../../../../../row_28/record_ball/capacitor/tick/README.md) on fresh copies, at one and two waits. The quadrature probabilities in the receipt are rounded predictions.

On calibration copies, after delivery and before splitting, transpose the stocks at the two ends of each path and undo the intermediate swaps. Use 1572–1592–1544–1547, then 1573–1575–1572–1592–1544–1220. These fourteen strokes keep both clock pairs in place, add two electric thirds at the exit and leave the leaf fixed. The projection onto $C_0-C_1$ after the first path alone is 3. The second path cancels it exactly. Orthogonality is preserved by the registered free dynamics. The calibration changes other records, so it stays on separate copies and never contributes to the source weight.

At the exit the square gap changes from 1 to −3. Take the phase increment between the two stamps on each preparation, then subtract the increments. The result $4g=1/27$ removes both fixed analyser angles and the unchanged linear phase. The replay recovers $g$ to within $2\times10^{-10}$ on the local phase branch even after adding 0.04 radians per comparison. Different path-dependent clock offsets or a change in the interval between the two copies require a separate calibration.

## What cancels

Write $s$ for a proposed physical log dilation. Let the oscillator price be $E=2166\arccos(2/3)/\sqrt5$ at the reference and $R=X_2/X_1$. Let $\beta$ denote the bridge quadratic energy coefficient per unit elapsed time, so $g=h\beta$. Assume the clamped response class of the [trace calculation](../NOTE.md) and that the clock remains a separable bridge under this variation. The pressure in units referenced to the bridge, converted back at the initial scale, is
$$
-\beta(0)\left.\frac{d}{ds}\frac{E(s)}{\beta(s)}\right|_0
=\frac{3249}{5}R'(0)+E\,\frac{g'(0)}{g(0)}.
$$
Indeed the additive pressure at a fixed energy standard is $3249R'/5+E h'/h$. The extra term $E\beta'/\beta$ is exactly the change of reference. For a pure fractional interval change $t$, $R'=-2(\sqrt5/3)\arccos(2/3)t$ and the corrected result vanishes. The tests also vary the clock energy alone and recover a nonzero correction. These identities are first variations. A finite difference of rounded probabilities needs an error allowance that grows as the separation falls.

This is a time comparison within the declared construction. Neither an angular cover nor a changed duration certifies a nonzero proper length change. Inferring absolute stress requires an independently stable energy reference or a bound on its drift, and an account of the supports.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain.hands
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Hands.lean")
~~~
