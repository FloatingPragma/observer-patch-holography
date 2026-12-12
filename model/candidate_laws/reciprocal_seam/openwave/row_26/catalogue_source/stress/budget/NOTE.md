# A finite ceiling on the same contact as the work measurement

**The signed reading and the uncertainty left in reconstructing its history have a common upper bound. At the reference the bound is attained.** When the voltage reading gains information to first order the decoder loses exactly the same amount of uncertainty. The sign and size follow from separately measured field work within a finite error.

[One outside receiver](ONE.md) · [Return phases](../../opening/PHASE.md) · [Continuous calibration](../blank/NOTE.md) · [Finite proof](Budget.lean) · [Replay](read.py) · [Predictions](readings.json) · [Controls](test_budget.py)

## Who keeps which record?

Use partners 1360241572 and 1360241575 at faces 77348–77458 from release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The chart supplies the contacts. The trials are calculated follow-ups. One partner stores the signed electric reading $Y$ immediately after service or parking, before free flight. The other keeps the history $L$ for a later comparison. A decoder sees only $Y$ when it predicts $L$. The work calibration uses return phases on separate copies.

On fraction $1-\epsilon$ of copies record a neutral blank. On the remaining fraction $\epsilon=1/1024$, choose voltage $i$ and service with probability $1/6+t x_i$ or voltage $i$ and park with probability $1/6-t x_i$. Use $\sum_i x_i=0$ and $|t|<1/18$ for the directions below. Service gives transfer or no transfer with equal probabilities. $L$ has ten possibilities including the blank. Parked and serviced histories without transfer are distinct even when they give the same electric distribution.

Multiply the electric reading by 204, round down and reduce modulo 32,768. This gives a 15-bit result. The stationary means are $-341/204,-306/204,-236/204$. Transfer adds three. Consequently **each conditional reading is a permutation of the c5 blank bins**. The voltage denominators set the pitch independently of the entropy comparison.

## Why the maximum is attained

Write $b$ for the blank histogram, $p$ for label probabilities, $\pi_l$ for the translations and $y_k=\sum_l p_l b_{\pi_l(k)}$. Given code $k$ assign history $l$ probability $p_l b_{\pi_l(k)}/y_k$. Score this prediction by the negative log of the probability given to the actual history. The mean score is $C=H(L\mid Y)$. The code entropy is $S=H(Y)$. In nats,

$$
 S+C=H(b)+H(p)=H(b)+H(p_0)-D(p\Vert p_0)\le H(b)+H(p_0).
$$

Here $p_0$ is the independent voltage and service preparation at $t=0$. The first equality is the entropy chain rule and the permutation property. The probabilities of the three classes (blank, parked, serviced) are fixed. Within each class $p_0$ is uniform, so the expectation of $\log p_0$ stays fixed. This gives the second equality. The bound is saturated exactly at $p_0$ by positivity of relative entropy. This works at every positive active fraction below one with any positive blank histogram. It gives $S'(0)+C'(0)=0$ for every admitted direction.

Freeze the decoder and code probabilities at the reference. The difference in expected frozen scores on opposite preparations divided by $2t$ equals the derivative exactly. Differentiating normalized probabilities adds a score term with zero mean. The remaining expectations are linear in the mixing probabilities. [Lean](Budget.lean) checks the split, finite upper bound and cancellation of the frozen score slopes under the displayed normalization and log-weight conditions. The Gaussian comparison is separate.

## What the detector resolves

Divide derivatives by the active fraction. The first and last directions span changes that preserve both preparation marginals. The table uses variance 8 as an example within the calibration interval. The replay also includes 6 and 10. These are calculated means.

| Direction in low, middle, high order | Field work slope | Code entropy slope | Decoder score slope |
|---|---:|---:|---:|
| $(-1,0,1)$ | $35/816$ | 0.09648107 | −0.09648107 |
| $(1,0,-1)$ | $-35/816$ | −0.09648107 | 0.09648107 |
| $(2,-3,1)$ | 0 | 0.00000035 | −0.00000035 |

The error in replacing $S'(0)/\epsilon$ by $18W/\sigma^2$ is below **0.00011** for each row throughout $6\le\sigma^2\le10$, with $W$ the indicated work slope. The sign of the first two responses is resolved. The third lies inside the error allowance. The bound for a linear combination scales with the absolute coefficients.

To check the error, use the [continuous estimate](../blank/NOTE.md) with the same mean shifts $\mu$ and signed weights $u$. Its dilution bound carries over because conditional expectation onto bins contracts the squared likelihood norms. For the blank score subtract the common conditional entropy $H(b)$. The remaining expected score on a shifted input is its divergence from the coded blank. On the continuous reading it is $\mu^2/(2\sigma^2)$.

For ordinary bins of width $\Delta=1/204$, the Gaussian log likelihood ratio has range at most $|\mu|\Delta/\sigma^2$ within each bin. The divergence lost inside a bin is the integral from 0 to 1 of the tilt parameter times the variance of this log ratio under the corresponding exponential tilt. Bounding that variance by a quarter of the squared range gives loss at most $(\Delta/3)^2/8$ since $|\mu|<2$.

Wrapping adds less than $10^{-85}$ per shift. Take the ordinary bin log likelihood of the central representative as a trial score on each wrapped bin. Its absolute value is below 28. For either Gaussian the tail beyond $32768\Delta/2>80$ has probability below $2e^{-304}$ by the normal tail bound. The normalization of the exponentiated score under the wrapped blank is at most $1+2e^{28-304}$. The unwrapped score outside the range is bounded by $|E|/3+1$ with $E$ the electric reading. Its lost expectation is below $10^{-120}$ by integrating the Gaussian tail using $\int_a^\infty z e^{-z^2/2}dz=e^{-a^2/2}$. Applying the variational lower bound on relative entropy to this trial score proves the claim. The replay adds the bin losses times $\sum|u_i|$ to the dilution bound. It integrates the central normal bins and their nearest reflected tails. The omitted probability is below double precision.

An independent decoder that guesses only from the prior gives zero slope. Merging the bins into eight groups changes the conditional histogram entropy with slope about −0.05381 per active fraction at variance 8 on the first direction. Thus a change of resolution can break the equality. The tests recompute the actual posterior on held mixtures and check the finite deficit from saturation, including a non-Gaussian blank.

## Which Einstein premise does this settle?

It proves a saturated bound for these two information readings and calibrates the signed reading against the field contribution on this contact. The decoder counts alternatives left about the recorded preparation. An independent relation to the proper boundary capacity $\eta A$ at fixed proper volume, including dependence on the choice of labels, would be required to substitute $C$ into the [stationarity theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean). Keeping the preparation marginals fixed does not establish that volume. The regional entropy and the total weighted stress including matter need their own identification. No area or attraction has been inferred from the information identity alone.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.budget
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | diff - "$d/readings.json"
python3 -B -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Budget.lean")
~~~
