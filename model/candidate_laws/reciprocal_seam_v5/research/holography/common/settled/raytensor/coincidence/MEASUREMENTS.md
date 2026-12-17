# What the counts measure

[Registration](README.md#2a--who-compares-what) · [Proof](PROOF.md) · [Plan](PLAN.md)

## 2a · Clock opportunities

[Reference sampler](reference.py) · [Counts](reference.json) · [Analysis](forecast.py) · [Literal follow-up](volume.json)

Use seed 202612171543, $2^{48}$ independent virtual cycles and cap $M=8192$. The grouped simulation integrates the held contrast out of the conditional survival law. For $U=(1+r^2)/2$, set $J_n=\int_0^1 U^n dr$, $I_n=\int_0^1 r^2 U^n dr$. Integration of the derivative of $rU^n$ gives
$$
 J_0=1,\quad I_n=(2-J_n)/(2n+3),\quad J_{n+1}=(I_n+J_n)/2,\quad
 \Pr(T>n)=3 c_n I_n .
$$
The disagreement mass at $n+1$ is $3 c_n(I_n-I_{n+1})$ and the tally return alone has mass $3c_n I_{n+1}/(2n+2)$. Split survivors in this order. The cap drops about .0374 expected pairs. For $n>0$, $J_n\le 2/n$ by $U\le\exp(-(1-r)/2)$. Since
$$
 3c_n I_n=6(c_n-c_{n+1})\frac{n+1}{n+3/2}(1-J_n/2),
$$
the omitted mean is in $[6c_M(M+1)(1-1/M)/(M+3/2),6c_M]$. Use $c_n\le1/\sqrt{n+1}$ by induction. The capped second moment $\sum_{n<M}(2n+1)\Pr(T>n)$ is at most $12\sqrt M$. Apply two-sided Bernstein with exponent 32, add $10^{-9}$ numerical allowance to the mean, then invert. The resulting reference rate is [.30010395466, .30010740232] rounded out, with midpoint estimate .30010567848 using the central tail correction. The estimate is .80 parts per million above $4/(3\pi\sqrt2)$. The interval is within 7 parts per million of that target. The excess concerns an apparatus rate per opportunity.

The count of disagreement stops divided by all launched cycles is .41651880332 at this cap. Its uncapped probability $A$ can exceed this fraction by the censoring bound $3 c_M/(M+1.5)$ plus sampling and rounding error. With a Hoeffding width $\sqrt{16/2^{48}}+10^{-10}$ the interval for $1-2\beta A$ gives the quoted dwell mean of $r^2$. This identity follows from the probability of a disagreement per live pair. The single literal bank of $2^{20}$ new cycles gives means .59960, .74114 and .49966 for launch, pair and hit. Its raw pair ratio has large fluctuations. The uncapped second moment of the dwell time diverges. The smaller literal tape in [reference.json](reference.json) stores checkpoints $2^j-1$ through 511.

Use the [older 64-turn survey](../../skywalk/README.md) with 65,536 replayed preparations and 17 clipped zero $s$ estimates only as a finite comparison. Average the capped expectation $\sum_{n<M}c_n(1-d)^n$ before inverting. At 8192 this gives .30443846 versus .30351193 for the capped uniform comparator. Clipped estimates do not establish exact zero disagreement on an individual native word. [Exact idle words](../transpose/README.md) explain why a fixed discrete supply need not have a finite uncapped mean.

## Apertures and a held normal

[Reader](reader.py) · [Histograms](marks.json) · [Report](forecast.py) · [New centre comparison](CENTRE.md)

Begin with the [equal-gain preparation](../matter/EQUAL.md), $d=7/128$. Each product score uses two independent copies. Keep misses and discards. Generate from the native filtered sign probabilities and the [two-sign gate](../UNIFORM.md) on 57 hidden pilots. Complement the decision for the other sign. Independent sign banks use $N=2^{60}$ trials in blocks of $2^{50}$, seed 202612171544. The shutter is measured by counting both nonblank signs after reversing the negative survey tilt. A separate simulation of $N$ clock cycles draws polar disagreement first. Conditional on survival through $j-1$ pairs the transverse return at $j$ has probability $1/(2j)$ in the absence of disagreement. Grouping exactly marginalizes the unobserved trials. The clock sampler integrates out the individual gating costs. The angular bank keeps those costs.

Report in units of $126\pi$ times the measured secant $18(Q_+-Q_-)/d^2$ at the pole, which tends to $|b|^2$ for ideal calibration. Here both readers use the equilibrium reference. Ten angular settings predict the withheld eleventh. The independent polarization redraws the input on both copies. The shuffle reassigns the entire pilot on the admission side.

| Input | From ten angular records | Held angular | Held clock, hit fraction | Held clock, cycles per pair | Original entropy ticket |
|---|---:|---:|---:|---:|---:|
| Sharp | $1.37117\pm.07191$ | $1.37120\pm.01776$ | $1.37184\pm.03551$ | $1.37015\pm.04439$ | $1.37169\pm.04057$ |
| Independent | $.65251\pm.07191$ | $.65062\pm.01776$ | $.64787\pm.03551$ | $.65351\pm.04439$ | $.65102\pm.04057$ |
| Shuffle | $-.00089\pm.07191$ | $.00284\pm.01776$ | $-.00485\pm.03551$ | $-.00090\pm.04439$ | $-.00014\pm.04057$ |

In the unit-gain rest run the central prediction before multiplying by $126\pi$ is .002526269. The angular estimate is .002526272 ± .000000135. The clock gives .002526251 ± .000000269. One label gives .001263138 ± .000000135 and separate sign gates give .005052545 ± .000000380 on the normalized clock. [Checks at all five settings](test_readings.py) include positive and negative predictions.

Use a per-proportion bound $\sqrt{32/(2N)}+5\,10^{-13}$, including a numerical allowance. Invert the hit frequency to $Q=2\nu^2/s^2$ or to $2Q^2=4\nu^2/s^2$ for the two-gate control. Both intervals transform monotonically. For the duration reading use the moment generating function derived by summing the survival probabilities,
$$
 M_\nu(t)=1+\frac{e^t-1}{\sqrt{\nu^2-(1-\nu^2)(e^t-1)}} .
$$
For the total $L$ in pairs, invert $tL\le N\log M_\nu(t)+32$ at $t=\pm2^{-29}$. The denominator stays positive throughout the tested range. Add $10^{-12}$ at the rate endpoints. Agreement of rate estimators uses the same bank. They are dependent. [The reference, aperture and centred tests](test_centred.py) use fewer than 2,000 such bounds together, giving total sampling exception at most $4000e^{-32}$ under the stated independent sampling model. The earlier ticket and source have their own published intervals. Simulation generators, registration, hardware errors and physical calibration are outside these confidence statements.

The equilibrium secant has population multiplier $(\beta/\beta_{\rm ideal})/(1+4\epsilon^2 d^4 q^2)$ relative to the tangent. Here the additional denominator changes the result by at most .24 parts per million on the stated single-setting tests. The new [central experiment](centred.py) uses the exact nonlinear inverse, seed 202612171559 and fresh histograms. The [independent sign comparison](../affinity/README.md) retains the unpooled distributions needed to test distinguishability.

### Cost

Confirmation takes $2/[p^2+(1-p)^2]$ accepted labels on average, four at the fair reference or $128/7$ proposals for one admitted pilot per label. [Agreement is minimal](../affinity/README.md) among symmetric, sufficient binary readers stopping on complete pairs. The subsequent masking can lose information. The new central comparison requires the same mean proposal budget again for the independent second pilot. The cost has zero first derivative about the fair reference. Counting every consumed label's full source action **per completed decision** would multiply that change by four at first order. The theorem compares separate calibration banks to the original action **per accepted offer**. The extra supplies, controller, duration and total physical energy have to be accounted for to transfer that identification.

## 2b · Volume, rim and entropy banks

[Generator](volume.py) · [Counts](volume.json) · [Unit and geometry assumptions](PROOF.md#2b--fixed-volume-and-the-local-tensor)

Use the sharp rest setting with gain one. Generate the equilibrium-reference activation separately from the native scores on the 57 pilots. Average over the polar angle to the sharp input by rotational symmetry of the admitted quadratic polynomial. For the interior use $\sin^2\theta\,d\theta$ normalized to the aperture. For H use $d\pi_*$ times the actual action ticket, which after the angular mean gives
$$
 16\sin^2\theta\,\cos\theta\,(\cos\theta-\cos r)\,d\theta/(\pi R).
$$
The H trial denominator includes every accepted offer, even when undisclosed. In a disclosed slot the entropy of the ternary answer in bits is $H_2(p)+p$. The opposite drives are complementary, so the binary part cancels exactly. The drive-independent waiting probability cancels too. Thus differences of disclosed D and B totals give the paired entropy increment without evaluating sampled logarithms.

The sampler sums the survival series for the independent success mark through index 64. Its omitted probability is at most $.51^{65}$. Separate grouped trials count the joint success on the rim, the joint success inside, a single-mark control and the masked labels. Use seed 202612171551 and $2^{56}$ trials per bank. The numerical quadrature has 20 Legendre nodes per variable. Doubling the order changes the probabilities by less than $10^{-14}$ on these settings. Use $3\,10^{-12}$ numerical allowance per probability. The sampling intervals condition on the supplied quadrature rule. They do not bound every departure from a continuous survey by an arbitrary finite implementation.

For each signed frequency subtract the opposite arm and multiply by 18. Divide relative rim and volume differences by their fair rates $1/2$ and $2^{-3/2}$. Call these estimates $a_r$ and $v_r$. Use $I(r)=(r-\sin r\cos r)/2$ and compute
$$
 C_{\rm est}=I(r)\cot r\,v_r-\tfrac12 R^2 a_r .
$$
Use the sum of absolute coefficients times the Hoeffding widths above with this bank size. For the entropy comparison the variance of an active indicator is at most the total disclosure probability $B$. Use $36(\sqrt{64B/N}+64/(3N)+3\,10^{-12})$. The record calibration, finite secant and moved-radius checks are separate from those intervals. Sampling the same joint mark three times by copying one outcome instead of using independent trials would only measure one mark.

## Replay

From the RER root, the default commands check the stored records. All scripts use the registration in [reference.py](reference.py). The clock count generator never reads the target coupling or the measured geometry. The volume generator uses the chosen background integration rule.

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled
p=$m.raytensor.coincidence
for trial in reference reader forecast volume frames centred
do
    .venv/bin/python -B -W error -m "$p.$trial"
done
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_readings" "$p.test_centred"
.venv/bin/python -B -m "$m.scopes.verify"
~~~
