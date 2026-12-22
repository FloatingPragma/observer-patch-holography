# Can a radial wave model predict measurements better than surface memory?

**1 · Two separate preparations.** The [same ordinary L3 settlements](../circulation/L3.md).
Receiver 0 and a separate check at 1279. Each origin counts
$\pi/(6\log 3)$ per active label. These histories have served
for other comparisons, including [order](ORDER_PLAN.md).
This is a follow-up with a fixed reader design before computing
the new forecasts. Allow no access to a later label within
the sealed survey when predicting an earlier reading.

**2a · Preparation of the predictors.** Take the first 15 smooth
components of the projected magnetic kick $H$, grouped by graph
eigenvalue as 3, 5, 3, 4. Use the scalar detector standard deviation
in each group as one unit. Map the groups to $\ell=1,2,3,3$ as an
explicit angular hypothesis. Within each sphere fit each predictor
only on the first 128 labels in components 1 to 8. Reserve the seven
highest components from all training. Subsequent predictions use
the last 16 measurements of that component only. No future source,
electric meter, current, sign or clock reading enters the prediction.

Model the force detector in these units as a boundary observation
of a scalar wave. For a ball, take eight positive zero-normal-derivative
frequencies of the regular radial solutions for each $\ell$. For
the surface take just $\sqrt{\ell(\ell+1)}$. For a third control
repeat the ball at $\ell=1$ for every component. Use lag covariance

$$
A e^{-\gamma |t|}\sum_n w_n\cos(c\,\alpha_n t)
$$

with positive weights normalized separately by angular group.
For the ball use weights proportional to
$[1-\ell(\ell+1)/\alpha_n^2]^{-1}\alpha_n^{-q}$.
Use $q=0,2$ and $c=0.005,0.010,\ldots,0.120$ per reference
interval, $\gamma=0,0.03,0.1,0.3$, $A=0.03,0.1,0.3,1,3$.
Add unit variance for detector noise. The surface uses the same
grid and additionally $c=0.15,0.2,0.3,0.4,0.5,0.6,0.8$.
Allow an exponential memory with the same scales and decays,
an unrestricted linear predictor with unit ridge penalty
per training row, and a zero forecast. Fit the covariance
models by minimum one-step squared error on the training
prefix, breaking ties by iteration order. Use the same
parameters at eight steps. Fit direct eight-step sums for
ridge using all complete training windows.

**Comparisons.** Predict the next kick, then separately the
sum of the next eight. For each start at 129 and advance by
the horizon, through the last complete block with a following
opening. Test on components 9 through 15 alone. Evaluate on
the withheld kick detector and on differences of the opening
electric meter less the actual transfers over the forecast
block. That subtraction belongs to the second readout only.
Retain endpoint correlations. The electric test can condition
on every kick measurement. Allow reuse of earlier kick
readings to roll the predictor forward. Compare the ball
to each of the five alternatives. Also compare every other
nonzero forecast to zero. Report all squared loss differences
and simultaneous intervals on gain against the latent sum.
Use the same kick units for both detectors. Divide 0.01
equally over 72 two-sided comparisons. For magnetic noise
use the predictable Gaussian exponential inequality on
loss differences with a union bound over 21 choices
$2^{-j}$, $j=0,\ldots,20$. Use an exact conditional normal
interval for the electric differences.

**2b · What could favour depth?** Require positive improvement
on both meters over the surface, the fixed angular control,
exponential, unrestricted memory and zero at the same horizon.
Even that comparison would concern these particular models.
A finite boundary convolution can exactly duplicate the
forecast and does not locate an observer at depth. No physical
radius, particle spectrum or redshift is inferred from the grid.
