# A flip at BD predicts a separate equatorial reading

[Plan](HELD_PLAN.md) · [Experiment](held.py) · [Counts](held.json) · [Checks](test_held.py) · [Implication](README.md)

**2a → 2b.** Use [the same v5 Level 202 opening](README.md#registration). Change the BD fraction $p$ from $31/64$ to $33/64$. Hold the proposed proper volume fixed during the change. A sharp flip probability on the source arm, measured before any area analysis, gives a finite forecast of the relative area at the tilted XY equator. Separate measurements use AC incidence, DB signs and D's first-arrival clock. The same calculation fails for a different preparation that retains the identical flip counts. This establishes an observer prediction on a specified survey protocol. The volume constraint is enforced by the experimenter.

## Forecast and held measurements

1. **B and D.** From $n=2^{30}$ offered primaries per setting record 260,078,221 and 276,815,641 changes respectively. Score zero for AC. A single enrolled DB turn changes a neutral endpoint with probability one half, hence $\widehat q=1-2\,\mathrm{changes}/n$. The predictor uses only this number and the reference $q_0=1/2,R_0=3/4$. Solve $q^{3/2}(\chi-\sin\chi\cos\chi)=q_0^{3/2}(\chi_0-\sin\chi_0\cos\chi_0)$ for $\chi$ and predict $q\sin^2\chi$. The left side increases strictly with interior angle. The area increases strictly with $q$ by [the positive weight](../sky/STATIONARITY.md).
2. **Tilted survey.** An independent controller uses the actual settings to keep volume equal. Its radii are 0.74046934 and 0.75987632. Each launch uses the [XY angular mixture and clock](VIEWS.md). One original XY shutter has insufficient contrast at the larger setting. Two in sequence reach $12\sqrt2/17$ and are used at both settings, including the control. Use $2^{29}$ completed signs or arrivals per setting. Count the misses separately. Withhold the programmed radii, true fractions and BD readings from the area estimator. A new arm counter gives $\widehat q$. For a sign matrix $U$ and clock vector $t$ estimated on the six signed poles, evaluate $u=Un$, $dT=t^t dn/[1-(t^t n)^2]$ at $n=e_Z$. On the tangent basis $e_X,e_Y$ form the Gram matrix
$$
 J=du^t du+(u^tdu)^t(u^tdu)/(1-|u|^2)-(1-|u|^2)dT^t dT .
$$
The independent estimate is $\widehat q\sqrt{\det J}$. It uses the static metric tested [separately at fixed incidence](OVERLAP.md). The interpretation as $A/(4\pi L^2)$ uses the round comparison. It does not measure the entire surface independently.
3. **Exchange and entropy.** On separate matched trials make the [ordered two-signal comparison](../skysource/BOOSTED.md) using the unprojected launch. For each pilot orientation use $n'=\lceil 2^{28}/\mu\rceil$ offered primaries at measured gain $\mu=49/16384$. The reversed-minus-parallel difference of the single ordered odd frequencies divided by $\mu$ gives $-W/k$. The separate fixed-receiver entropy uses its 19 attained bins. The aggregate rejection is recorded separately since its probability is constant. Keep the sign of the action and the gain fixed across settings.
4. **Control.** Reuse the BD counts unchanged. Keep $R=3/4$ through both settings instead of equalizing volume. The first prediction is deliberately left unchanged.

| Slope with respect to $p$ | Estimate | Simultaneous bounds |
|---|---:|---:|
| BD forecast of $A/(4\pi L^2)$ | −.096757 | [−.098073, −.095441] |
| Independent tilted survey | −.097548 | [−.144946, −.050147] |
| Negative exchange score $-W/k$ | −.095926 | [−.134207, −.057644] |
| Survey with $R$ held fixed | −.562210 | [−.609605, −.514812] |

The measured entropy secant in units of $\ln2$ is +.09684, descriptive only. The exact **infinitesimal** area slope on the equal-volume family is −.09686932. These are different quantities. The exact finite secant lies inside the first three intervals. The control has slope $-R^2=-9/16$ and excludes the forecast.

## Error budget

With $s=24$ the Bernoulli arm probabilities use half-width $\sqrt{s/(2n)}$ and each sign mean uses $\sqrt{2s/2^{29}}$. Clock log rates are bounded by 12. Use a two-sided Poisson Bernstein bound with tolerance .00105 and the [first-return tail](VIEWS.md). The ordered exchange frequencies are below $\mu/2$. The Bernstein half-width for their gain-corrected difference is $2[\sqrt{s/(n'\mu)}+2s/(3n'\mu)]$. Union over six arm counts, 72 sign means, 48 log rates and four exchange counts gives failure probability below $10^{-8}$. This covers sampling at the specified exact apparatus gains. [Interval arithmetic](held.py) propagates the count errors through the determinant and uses opposite endpoints for differences. The scalar volume inversion is numerical, with $10^{-10}$ padding and a volume replay check. No bounds on apparatus mismatch, long-term stability, physical duration or free motion are included.
