# Two arrivals predict both bearings after a charge calibration

**The local receiver’s charge readings determine the ratio of its two spectral lines.** With that calibration, two packet arrivals suffice to separate the material response from a possible extra frequency-independent delay of the same spatial form. Both bearings can then be withheld. The predicted turns agree with the [time-domain replay](../../flight/traces.json) within $9\times10^{-17}$ in scaled units. At this order the inferred extra delay is consistent with zero.

[Calculation](predict.py) · [Numbers](readings.json) · [Tests](test_predict.py) · [Independent strengths allowed](../NOTE.md)

## Calibrate before reading the turns

Use the [local charge experiment](../../clock/NOTE.md) at B. For each preparation and phase use only the recorded probabilities of the three lower addresses at elapsed exposures 1 and 2. Score them $-1,0,1$ and take the finite phase and preparation differences in that experiment. This gives $z_1=-0.10466208$ and $z_2=0.26554321$. Solve
$$
 z_t=k_X\sin(Xt)+k_Y\sin(Yt),\qquad t=1,2.
$$
The calibrated gaps give $k_X=-0.33154072$ and $k_Y=0.64852777$. The identification of this local transfer with the leading remote variation uses the [isolated weak-contact limit](../../LIMIT.md). The response of a sine line of frequency $x$ has frequency dependence $x/(x^2-\nu^2)$ below the line. Thus the relative strength in the convention of the [two-line separation](../NOTE.md) is $r=-(k_X/X)/(k_Y/Y)=0.13067322$.

Allow an unknown amplitude $b$ and a constant $d$ in the coefficient of the transmitted phase $i\nu A(\nu)/R$,
$$
 A(\nu)=d+b\,M(\nu),\qquad M(\nu)=
 \frac{1}{1-(\nu/Y)^2}-\frac{r}{1-(\nu/X)^2}.
$$
Keep the same source, placements, orientations, weak derivatives, time axis and bands as the [packet experiment](../../flight/NOTE.md). Average against its squared envelope on band $j$. Write
$$
 m_j=\langle M+\nu M'\rangle_j,\qquad
 n_j=\langle\nu^2 M\rangle_j/\langle\nu^2\rangle_j .
$$
The scaled arrival $u_j=gR\,\delta n_{{\rm arrival},j}$ and scaled bearing $v_j=-\beta gR^2\delta\theta_j/c$ then satisfy $u_j=d+b m_j$, $v_j=d+b n_j$. The measured charge strengths fix the shape. No arrival or angle chooses $r$.

## Two readings and two predictions

Here $m_1=1.166144$, $m_2=2.074316$, $n_1=0.965032$ and $n_2=1.204318$. Consequently
$$
 b=\frac{u_2-u_1}{m_2-m_1},\qquad
 d=u_1+\alpha(u_1-u_2),\qquad \alpha=\frac{m_1}{m_2-m_1}.
$$

Use B’s two arrivals from the [causal integration](../../flight/causal.py), leaving its comparisons with C untouched. The weights of the arrivals in $d$ are $2.28405532,-1.28405532$. The inferred $d$ is $1.39\times10^{-16}$ and $b=7.26621\times10^{-5}$.

| Band centre | Input arrival | Predicted scaled bearing | Absolute discrepancy |
|---:|---:|---:|---:|
| 0.10 | $8.47344604\times10^{-5}$ | $7.01212534\times10^{-5}$ | $8.66\times10^{-17}$ or less |
| 0.17 | $1.50724188\times10^{-4}$ | $8.75082945\times10^{-5}$ | $7.27\times10^{-17}$ or less |

Using just the first packet’s arrival and bearing instead predicts both readings on the second packet to within $4\times10^{-16}$. These are comparisons within a single simulation. The [limiting response](../../flight/LIMIT.md) has $d=0$ exactly in the stated decomposition, because the two material terms reproduce it and $m_2\ne m_1$.

**Controls.** An added $10^{-5}$ shift on all four scaled readings is recovered. Adding $10^{-5}$ only to the $X$ coefficient instead would produce an apparent constant above $9\times10^{-6}$ from the two arrivals alone. Both held bearing residuals then exceed $10^{-8}$. The ability to detect that discrepancy depends on resolution.

## Sensitivity and scope

For an input charge histogram within $10^{-6}$ in total variation, its mean score error is at most $2\times10^{-6}$. The phase and preparation differences amplify this by at most $8(1+\sqrt2)$, giving an allowance of $4\times10^{-5}$ for each $z_t$. Use $1.68676<s<1.68677$ with $X=(s+1)/2$ and $Y=(s-1)/2$. The rational interval calculation bounds the sines at each midpoint through degree 23, adds the next term and the argument half-width, and uses the [packet moment bounds](../separate.py) with exact bands. It gives
$$
 0.13061<r<0.13074,\quad 0.90801<m_2-m_1<0.90833,\quad
 1.28376<\alpha<1.28436.
$$
At the recorded arrival spacing this calibration uncertainty costs less than $2\times10^{-8}$ in $d$. An additional absolute error $e$ per scaled arrival costs at most $3.57e$ by the triangle inequality. That smaller amplification than the three-parameter experiment depends on the independent line calibration. Neither number includes model truncation, imperfect clock settings or uncertainty in the spatial dependence.

This comparison concerns the mixed source-rate and receiver-placement derivative only. It tests an added achromatic contribution with the same inverse-impact dependence and gradient. A placement-independent effect, a different geometry, collective feedback and higher orders require distinct comparisons. The fitted amplitude is a detector diagnostic. It gives no Newton coupling.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.dispersion.calibrated
python3 -B -W error -m "$p.predict" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/medium/autonomous/dispersion/calibrated
~~~
