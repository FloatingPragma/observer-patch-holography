# A flux reading when neither home moves charge

**On three settled spheres observer 0 measures electric changes
where both homes stay at unit load.** Fixed offsets on each
electric meter cancel. A conditional prediction for six light
directions follows without an upper bound on the areas of the
apertures. The data establish the detector contrast. Interpreting
it as a gravitational source still requires physical premises.

[Plan](FOCUS_PLAN.md) · [Reader](focus.py) · [All contrasts](focus.json)
· [Independent check](audit_focus.py) · [Finite implication](Focus.lean)

## 1 · Keep the preparation, change the comparison

Use each [sealed survey](README.md) separately at 0 and verify
at 1279. Keep the same origin reference intervals $\pi/(6\log 3)$
and labels 129 through the penultimate write. Receiver 0
can identify quiet edges from the transaction words. Require
both homes to begin and end **every contact** of the write
at one. No transfer occurs there. Other homes can still move
and the edge may carry a signal from earlier writes.

Use [the local forecast](LOCAL.md) as the edge weight $w_{et}$
for the electric change. Set it to zero outside the chosen
comparisons. For the quiet control use just the imaginary
history. For the separate positive and negative moving samples
include the actual signed transfer in the weight. In the
smooth comparison use the first 63 components of the predicted
impulse on all edges. Keep the electric readings unfiltered
and leave the actual transfers in the measured changes.
Knowing which homes moved is part of this retrospective
comparison. It earns no prediction of where they moved.

## 2a · Electric contrast at a single receiver

Write $Y_{et}$ for the opening mean, which measures the signal
just before write $t$. Zero-pad the weights. With $i=(e,t)$
define

$$
C=\sum_{et} w_{et}(Y_{e,t+1}-Y_{et})=\sum_i b_i Y_i,\qquad
b_{et}=w_{e,t-1}-w_{et},\qquad B=\sum_i b_i^2.
$$

Each edge has $\sum_t b_{et}=0$. The [offset identity](../rest/Aperture.lean)
cancels any fixed detector offset even if the realized weights
vary in time. Time-varying offsets require another calibration.
Condition on the steering, traces and nonterminal closing errors.
The opening means have independent errors of variance 3.
Each shared endpoint enters once, giving standard error
$\sqrt{3B}$. With $L=\max(0,|C|-z\sqrt{3B})$, the ideal
offset-free readings $\mu_i$ satisfy, on the coverage event,

$$
\left|\sum_i b_i\mu_i\right|\ge L,\qquad
\sum_i\mu_i^2\ge L^2/B .
$$

The [saved report](focus.json) uses the planned 18 comparisons
at total error 0.01. The 63-mode choice followed the earlier
resolution scores. To allow that choice the table below widens
the family to five unfiltered comparisons and all eight distinct
proper projections on each sphere, 39 in all. Set
$z=\Phi^{-1}(1-0.01/78)=3.655771$.
Recompute the last column as
$3\max(0,|C|/\mathrm{SE}-z)^2$, here rounded down. This accounts
for the cutoff choice within those projections. The comparison
remains a follow-up on known histories.

| Start | Weights | Edge changes | Distinct edge openings | Contrast | Standard error | Lower bound on summed squared signal |
|---|---|---:|---:|---:|---:|---:|
| 717002 | Quiet | 8,019,602 | 8,083,159 | 44,215.24 | 343.41 | 46,947 |
| 818010 | Quiet | 720,775 | 729,752 | 12,657.69 | 160.61 | 16,944 |
| 919006 | Quiet | 2,984,717 | 3,011,550 | 36,053.60 | 282.41 | 46,135 |
| 717002 | First 63 | 8,177,280 | 8,179,200 | 377.24 | 41.34 | 89 |
| 818010 | First 63 | 739,200 | 741,120 | 92.13 | 16.64 | 10 |
| 919006 | First 63 | 3,048,960 | 3,050,880 | 328.74 | 31.90 | 132 |

All 18 measured contrasts remain positive at the wider cutoff.
The history-only weights also resolve a quiet signal. The
moving contrasts include the transfers themselves. These
overlapping bounds cannot be added or differenced to assign
energy to a particle. The signal bound uses the sampled
openings, including the opening immediately after a quiet write.

## 2b · Which light readings follow conditionally?

Give each sampled opening a positive area $a_i$ and convert
its reading to physical signed flux $e\mu_i$ with $e>0$.
Let $E_i$ be the aperture integral of energy density and
$F_i$ the aperture integral of the mean $-d\theta/d\lambda$
for [six opposite null directions](../fringe/BOUND.md#2b--conditional-prediction-for-six-beams)
in one local frame with a common affine normalization.
The [aperture argument](../rest/APERTURE.md) needs

$$
 E_i\ge\frac{(e\mu_i)^2}{2a_i},\qquad
 F_i\ge\frac{4\kappa}{3}E_i,\qquad \kappa>0.
$$

For electromagnetic energy the first is a surface
Cauchy–Schwarz bound. The second uses the optical relation for
twist-free beams, traceless Maxwell stress, null balance at
the stated coupling and nonnegative other null contributions.
Under those premises [Shuttle.Focus.fixed](Focus.lean) gives

$$
\frac{\sum_i a_iF_i}{\kappa e^2}\ge\frac{2L^2}{3B}.
$$

The wider quiet bounds on this ratio exceed 31,298, 11,296 and
30,757 respectively, using the unrounded contrasts. Each
integrated reading carries its own area factor. This removes
the need for a common area cap. With separate calibrated flux
units $e_i$, remove offsets in detector units first and replace
$B$ by $\sum_i (b_i/e_i)^2$ in the bound for
$\sum_i a_iF_i/\kappa$. [Shuttle.Focus.varying](Focus.lean)
checks this step as well.

These sums sample apertures on specified cuts. They do not
synchronize the homes, measure a volume or predict a single
ray's trajectory. The native data leave the physical flux map,
stress calibration and optical coupling open. A decisive new
comparison would identify the same apertures by independent
ranging and test the source-to-focusing relation on those
reports. A nonzero flux contrast alone cannot fix it.
