# How much field cost do the transported hands actually constrain?

**The longitudinal phase on a recorded path is a directional
derivative of the quadratic electric cost.** The path specifies
the direction. Separate opening meters resolve this combination
across the 127 paths in one L3 history and the 217 paths in the
L2 panel. Each individual path has a noisy estimate. The test
leaves most of the field cost, the total work and any coupling
to gravity unresolved.

[Retrospective plan](WORK_PLAN.md) · [Same releases](PHASE.md) ·
[Reader](work.py) · [Reverse traversal](work_check.py) ·
[Measurements](work.json) · [Controls](test_work.py)

## 1 · The finite identity

Use the first 22 active labels from home 0's verified delivery on
each [random settlement](phase_view/manifest.json). The origin
reference interval is $\pi/(6\log3)$. Align comparisons as in the
[electrical test](PHASE.md). For the 21 closes with a following
opening, let $x_r=P\sum_{a\le r}j_a$ be the predicted longitudinal
electric component from the transfers, with the stated initial
zero. Use the same incidence $D$ and gradient projection $P$.
For hand $i$ let $d_{it}$ count crossings during write $t$,
with plus for lower home to higher, including its neutral tail
through release. Set the hand position after release to its final
detector address for this calculation. Define

$$
 k_{ir}=P\sum_{t>r}d_{it}
 =D^\top(DD^\top)^+
      (e_{\text{home at close }r}-e_{\text{detector}}).
$$

The intermediate addresses cancel. The two formulas give independent
computations from [actual slots](work_check.py) and [endpoints](work.py).
By the [central phase identity](PHASE.md) and exchanging two finite sums,

$$
 \Phi_i=\frac5{18}\sum_t d_{it}^\top\sum_{r<t} x_r
       =\frac5{18}\langle k_i,x\rangle
       =\frac53\left.\frac{d}{dz}Q(x+z k_i)\right|_{z=0},
 \qquad Q(x)=\frac1{12}\sum_r\|x_r\|^2 .
$$

Indeed the [action convention](../../unison_loom/ACTION.md#work-and-stability)
gives $\|Y\|^2=1/6$. Each central longitudinal kinetic contribution
is therefore $\|x_r\|^2/12$. The sum uses one sample per write,
without a time integral or physical volume conversion. Reversing
the source flips the derivative and preserves $Q$. The derivative
specifies a comparison of calibrated predictions. No arm of the
experiment actually varied a continuous source by $z$.

[Four finite Lean checks](PathWork.lean) prove the change in
summation order given preservation of the pairing, the exact
quadratic expansion, insensitivity to an orthogonal component
and the cost bound below. The expansion is
$Q(x+zk)=Q(x)+3z\Phi/5+z^2Q(k)$ for every real $z$.
The path construction, field normalization, projection and noise
event are separate inputs. Lean does not certify the floating
point archives or a physical choice of energy.

## 2a · Can those combinations be read independently?

Let $K$ contain the $k_i$ as columns. In the specified apparatus
the next opening averages $y$ have independent conditional errors
of variance three. The predicted phase has a noisy linear estimate
$(5/18)K^\top y$. It is an **unwrapped** prediction of the
longitudinal part alone. A sign cannot by itself supply that
angle. The full covariance is $3(5/18)^2 K^\top K$. Dropping the
off-diagonal entries would count overlapping reports incorrectly.

Choose $v=K(K^\top K)^+K^\top x$ from the comparison words and
trajectories alone. No sign, measured gain or observed meter mean
selects this direction. Stack disjoint starts for L2. Then
$M=\langle v,y\rangle/\|v\|$ has predicted mean $\|v\|$ and
one standard error $\sqrt3$. For any actual gradient signal $X$
in these units, Cauchy–Schwarz on the five-error event gives

$$
 Q(X)\ \ge\ \frac1{12}\left(\max(0,M-5\sqrt3)\right)^2 .
$$

The same bound applies to the sum over the projection of $X$
onto the path span. It requires an identified meter, scale and
zero. It does not require that $X$ have the shape predicted by
the transfers. Two readers agree to $6\times10^{-13}$ on the
contrasts and Gram matrices. The angle calculation agrees with
the link response within $2\times10^{-13}$.

| Panel | Predicted $M$ | Read $M$ | Predicted squared norm in path span | Predicted $Q$ over all modes | Five-error lower bound |
|---|---:|---:|---:|---:|---:|
| L3-1563001 | 16.634 | 15.164 ± 1.732 | 4.60% | 501.02 | 3.525 |
| L2, eight histories | 25.220 | 25.129 ± 1.732 | 5.36% | 989.68 | 22.600 |

The best expected individual signal is 2.49 errors at home 30,
label 18 on L3, and 3.07 at home 37, label 22 on L2-1562006.
No individual estimate exceeds four errors in absolute value.
The two leading aggregate readings combine many detectors.
The L2 bound concerns the **sum over eight separate runs**.
Four individual L2 starts have zero lower bound.

### Two checks after seeing the main results

* **Remove the earlier calibration.** Let $z$ be the time-centred
  prediction used for that start's gain. Subtract from $v$ its
  projection along the part of $z$ inside the path span. The
  remaining combination is orthogonal to $z$ and its Gaussian
  error is independent of the earlier gain error. L3 predicts
  12.649 and reads 10.447, L2 predicts 17.747 and reads 16.644,
  both with error 1.732. They exceed zero by 6.03 and 9.61 errors.
  This check still uses the absolute meter calibration.
* **Remove arbitrary static edge offsets.** Project $x$, the
  meters and each path column off the temporal mean per edge
  before forming the contrast. L3 predicts 21.425 and reads
  22.337, L2 predicts 31.126 and reads 33.742, with error 1.732.
  This uses additional temporal differences. The resulting
  34.25% and 36.85% apply to the **varying part** and a changed
  set of directions. They are not estimates of the fractions
  in the table.

Both checks reuse the measurements. A control adds the component
of $x$ perpendicular to all columns to the meters. Every original
path contrast stays fixed even though this component has positive
cost. The central energy outside those directions cannot be
determined by them.

## 2b · Which gravity premise is still missing?

The second receiver checks the same reports. What the observers
can agree on is a positive lower bound on one calibrated sum of
electric kinetic terms. It counts repeated measurements of a
field and cannot be used as a mass of a body. The [lost-pair
control](../payment/README.md) already shows why a single electric
reading cannot weigh a cancellation. The [finite source budget](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)
requires work, uncovered stores, boundary and bulk corrections,
and the weak-field clock and flux relations on the same system.
It would be circular to supply those relations from this phase.
The [local stationarity test](../entropy/README.md) leaves an
independent fixed-volume area response open as well.
