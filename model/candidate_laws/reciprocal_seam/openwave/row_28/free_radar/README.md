# A free reflector’s seventh return

**A tighter reduction of the same recorded angles** gives [simultaneous limits for both kinds of motion](../sky_radar/angular/README.md). On the Level 202 double-pulse clock, rates from 0.007115 per reference radian are excluded for a free reflector and rates from 0.000220195 for one following the expansion. A stationary flat path passes. The original analysis below retains its own uncertainty calculation for comparison.

A central observer can use two round trips to predict a third for a freely moving radial reflector at **finite** separation. The reflector may start with any radial velocity. On the same seven archived tagged exchanges at Level 202, the double-duty clock rules out every constant-curvature rate $H\ge0.00865$ per single-duty hand radian under the prompt-light, free-motion and proper-clock hypotheses. A flat stationary reflector with a constant round trip of 1.448 radians is compatible with all seven readings. Level 13 gives the corresponding upper exclusion threshold 0.00805. These are branch tests in hand units. The native tags travel on productive services, and these data supply neither an independent release nor an SI vacuum scale. [Raw inputs and all intervals](readings.json) · [Archived clock-count panels](../comoving_echo/results.json)

## An exact finite-arm forecast

Place a central geodesic observer and a freely falling radial target in a region with constant positive sectional curvature $H^2/c^2$. Restrict both to the same radial time–distance plane, allow it to cross the central observer, and require two radial null legs with an immediate identified reflection. If a launch and its return occur at central proper times $s,r$, assign the reflection midpoint $t=(r+s)/2$ and signed radial coordinate $x=\sigma c(r-s)/2$, where $\sigma$ indicates the side of the observer. No distant synchronized clock, comoving initial velocity, global continuation or horizon observation enters the calculation.

The radial de Sitter metric in areal radius $R$ is $-c^2 f\,dt^2+dR^2/f$ with $f=1-(HR/c)^2$. The central null-flight integral gives $x=(c/H)\operatorname{artanh}(HR/c)$. In radar coordinates the metric is $\operatorname{sech}^2(Hx/c)(-c^2dt^2+dx^2)$. The radial timelike geodesic equation, parametrized by the measured midpoint time, gives

$$x''=Hc\tanh(Hx/c)(1-x'^2/c^2).$$

Thus $Y=(c/H)\sinh(Hx/c)$ satisfies $Y''=H^2Y$. The two velocity terms cancel. For three equally spaced midpoints the exact finite-arm relation is $Y_3=2\cosh(H\Delta t)Y_2-Y_1$. Applying that formula directly to the uncorrected radar distance $x$ produces a wrong answer on the finite free-arm control below. The flat limit has $x''=0$.

For arbitrary launch times, define $z=\exp(Hs)$ and $w=\exp(Hr)$. Choose the initial side as positive. Substitution of $Y=Ae^{Ht}+Be^{-Ht}$ into the radar relation gives $\sigma(w-z)=a zw+b$. For the same-sided branch this is $w-z=a zw+b$. From two distinct round trips, the slope is the change in $w-z$ divided by the change in $zw$ and the intercept is $b=w_1-z_1-a z_1w_1$. The next return is

$$w_3=(z_3+b)/(1-a z_3).$$

If the earlier and later sides are unknown, infer the slope from the **signed** differences and use $w_3=(z_3+\sigma_3 b)/(1-\sigma_3 a z_3)$. A nonzero $Ae^{Ht}+Be^{-Ht}$ can cross zero at most once. Relative to the first positive reading, the three possible side triples are $(+,+,+),(+,+,-),(+,-,-)$. The flat affine law for signed radar distance has the same one-crossing condition. Only the third **launch** enters the forecast. The denominator must remain positive for the specified reception window. Two earlier returns determine the trajectory constants. The curvature rate is supplied independently for each tested hypothesis. For $H=0$ the affine flat-space return map gives a second independent forecast. The Lean file checks the transformed acceleration algebra, equal-step recurrence, slope identification and forecast from the return relation. The geometric derivation above establishes the premises of that algebra. [Finite proof](FreeRadar.lean) · [Reduction](measure.py)

## Native readings

Use the enrolled slot-zero beacon at each level. The launches are at central versions 9, 18, 27, 35, 44, 53 and 61. We fix the first and fourth round trips as calibration, reserve the seventh for comparison, and check the other four against the same trajectory. This is a retrospective holdout from a previously published panel. Clocks are unwrapped independently from the deposited quadrature counts. The previously computed simultaneous 99% error bound covers all four central and two remote hands at all appointments. Widen it to 0.008273 raw radians per timestamp and divide by the instrument duty, so a two-pulse appointment has half the phase error in the single-duty comparison unit. Outward interval arithmetic propagates all start and return boxes, including the reserved launch, through the forecast.

| Double-duty panel using $H=0.01$ per single-duty phase radian | Seventh duration forecast | Seventh duration observed | All $H$ at or above this value excluded |
|---|---|---|---:|
| Level 13, observer 0 and owner 268435456 | [1.46237, 1.53738] | [1.43948, 1.45603] | 0.00805 |
| Level 202, observer 0 and owner 1597151106 | [1.45826, 1.53326] | [1.44010, 1.45666] | 0.00865 |

The displayed individual forecast assumes the same side at all three readings. Testing the other two sign patterns on Level 202 at $H=0.01$ gives a negative duration for the late-crossing branch and [4.6009, 4.6928] for the early-crossing branch. Both exclude the observed seventh. An exact synthetic crossing gives exponential returns $10/9,20/13,7/3$ for launches $1,3/2,2$ and passes the $(+,-,-)$ forecast. On the single-duty panels the seventh return alone leaves $H=0.01$ unresolved. At the fixed trial $H=0.02$ all four panels reject the held seventh under the specified interpretation. The three-return bound allows a nonzero initial peculiar velocity. Earlier, the stronger freely **comoving** assumption gave a tighter bound on the growth of the scale factor. [Comoving comparison](../comoving_echo/README.md)

**Why the excluded rates form a whole interval.** Let $a,b>0$ be the two successive midpoint time gaps and $g$ a lower bound on both. In the interpolation of $Y$ at the middle time from its two endpoints, the triangle inequality bounds $|Y_{\rm middle}|$ using the absolute endpoint values even when the target changes sides. The sum of the two positive weights is $\cosh(H(a-b)/2)/\cosh(H(a+b)/2)\le1/\cosh(Hg)$. With $c=1$ in measured radar units, take $m$ as a lower bound on the middle radar distance and $M$ as an upper bound on both endpoint distances. Compatibility requires $\cosh(Hg)\le\sinh(HM)/\sinh(Hm)$. The right side is at most $(M/m) e^{H(M-m)}$, since $\sinh x/x=\int_0^1\cosh(ux)du$. Find a threshold where $\cosh(Hg)e^{-H(M-m)}>M/m$ and $g\tanh(Hg)>M-m$. The second inequality makes the left side strictly increasing for all larger rates. The program certifies these inequalities with outward arithmetic on a grid of $10^{-5}$ per single-duty radian. The thresholds are conservative exclusions. Smaller rates need their own tests.

## Controls and physical scope

* The flat correlated witness lies strictly inside each of the seven measured duration intervals on all four panels. Their 14 endpoint readings are distinct, so one can choose compatible launch and return times simultaneously for the same constant duration.
* Rebook the native acknowledgments from owner 1597151106 to observer 0 (1597151118). Keep their clock counts, enrollments, tagged launches and actual productive contact schedules fixed. For each launch wait one extra productive appointment at the remote end. On the seventh, the ordinary comparison reads 61 → 62 → 63. Deferring publication at the remote end to its next productive appointment gives a central receipt at version 64 and adds [0.71484, 0.73140] central radians. The remote clock bounds its wait by [0.70646, 0.73956] radians. The rebooking is a counterfactual passive reporting rule on the native schedules. It demonstrates sensitivity to the reply protocol, while the original schedule contains no independent measurement of free motion or immediate optical reflection.
* In a supplied exact free-motion control, exponentiated launch timestamps are $1,4/3,16/9$, and the first two return timestamps are $9/7,7/4$. The curved prediction $137/56$ and flat-inertial prediction $343/144$ differ on the reserved third echo. A supported reflector and extra central-clock delays of $0$, $0.02062$ and $0.06795$ in the $H=1$ reference unit reproduce all three curved returns. A separate finite arm has $YH/c=3/4,9/8,33/16$. Its exact last radar length is $1.47124c/H$. Using the uncorrected short-arm recurrence gives $1.72450c/H$.
* To tie this comparison to a vacuum term, independently establish the physical free radial preparation, the prompt-light and latency bounds, the proper-clock scale, and the material stress or constant-curvature reference on this same region. A local radial sectional curvature alone can also contain material or Weyl curvature. A source-derived rate produces a held prediction. Choosing a rate to match the returns would be a curvature fit. A link to the fixed Level 202 area remains a separate premise of the screen mechanism. [Vacuum and stress](../volume_readout/VACUUM.md) · [Fixed-screen theorem and falsifier](../CLOSEOUT_20261206.md)

For sensitivity planning on the stated screen branch only, $H_*t_P=2^{-L}\sqrt{\pi/(5P_*)}$. The fractional second difference of $Y$ is $4\sinh^2(H_*\Delta t/2)$. It is 0.097086 for one proper Planck time at Level 1 or two at Level 2, and $9.3243\times10^{-123}$ for one proper Planck time at Level 202. Neither the clock’s seconds per radian nor the transfer from a smaller sphere follows from this echo sequence.

## Reproduce

From the research checkout root, the first command uses the deposited clock counts and slot records. The optional mount check re-acquires the native journal, material and clock inputs for both published panels. Both manifest digests are in the result.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.free_radar.measure
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m" --archive "$archive"
cd Lean
lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_28/free_radar/FreeRadar.lean
```
