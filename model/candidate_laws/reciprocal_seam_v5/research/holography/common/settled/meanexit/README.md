# A local clock for the de Sitter conformal weight

**2a · What one source pair can measure.** Two means on its own appointments determine both distances to the absorbing contacts, up to reversal. They predict an exponentially weighted count on that clock. Every comparison passes on the **84 + 35** monitored cuts of [the two lines](../walk/README.md). No exit sign or remote timestamp enters this inverse.

**2b · A geometric test.** With one independent curvature calibration, that count gives the de Sitter vacuum-ball weight exactly on a proper diameter. A different detector on the four central homes provides a test of this interpretation. At exact timing, their first joint returns select **flat** among the static flat and positive-curvature models if these particular signals measure radial null time on that ruler. A discrete exchange can instead count contacts. The timing test is conditional on the signal and clock interpretation.

[Initial plan](PLAN.md) · [Source-local extension](local.py) · [Exit and return readers](clock.py) · [Exact readings](readings.json) · [Tests](test_clock.py)

## Distances from one local record

Use v5 job 20261216-v5-r13952-02, Level 202 shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Apply the [walk preparation, acceptance and detector](../walk/README.md) to each of the nine-contact and seven-contact lines. The latter extends roster 204. Keep the sharp locations after every active operation. This is a supplied one-neutral release on registered links with all other active seats vacant. The archive supplies the registrations. The whole ensemble of repeated releases is a prediction.

In a trial with accepted incoming signal at contact $x$, let $I_j$ denote another incoming signal at the same contact at local appointment $j$. Include $I_0=1$. Index every source appointment, including the empty ones. Stop when either boundary contact sees the signal and parks it. Treat later source reads as zero. Write
$$
 Y(z)=\sum_{j\ge0}I_j z^j,\qquad G(z)=\mathbb E Y(z).
$$
Measure $g=\mathbb E\sum I_j$ and $d=\mathbb E\sum jI_j$. Then the two distances $u,v$ in contact intervals, without their order, are the roots of
$$
 t^2-nt+P=0,\qquad P=1+3d/g,\qquad n=2P/g.
$$
For example $(2,6)$ and $(3,3)$ have identical $g=3$. They give $d=11$ and $8$ respectively. A single count misses this difference.

**Proof.** The monitored neutral comparison sends the marker to each endpoint with probability $1/2$, conditional on its incoming record. The next incident comparison is the adjacent one on the selected side. For each transition of this contact walk in a closed excursion there is one reverse traversal. The appointment gaps in the two senses sum to one period of the list. A return after $k$ hops therefore lands on appointment $j=k/2$ of the source. This is a count in the paired journal.

For $z=\sec^2 y$ the generating sum is the diagonal entry of $(1-\sqrt z\,Q)^{-1}$ for the fair nearest-neighbour walk $Q$ on the $n-1$ interior contacts. The determinant on $m$ consecutive sites satisfies $D_0=D_1=1$, $D_m=D_{m-1}-zD_{m-2}/4$. Cofactor expansion gives
$$
 G(z)=\frac{D_{u-1}D_{v-1}}{D_{n-1}}
      =2\cot y\,\frac{\sin(uy)\sin(vy)}{\sin(ny)} .
$$
Indeed $D_m=(2\cos y)^{-m}\sin((m+1)y)/\sin y$. For $ny<\pi$ every leading minor is positive and the positive series converges, as the largest eigenvalue of $Q$ is $\cos(\pi/n)$. Expand around $y=0$. Since $z=1+y^2+O(y^4)$, $g=2uv/n$ and $G'(1)/g=(uv-1)/3$, proving the inverse.

## Positive weights, with finite variance

On a straight proper diameter with interval $\ell$, set $R=n\ell/2$, $r=|u-v|\ell/2$. For $0<HR<\pi/2$, put $y=H\ell/2$, $z=\sec^2 y$. Subtracting two cosines yields
$$
 \boxed{\displaystyle
 \frac{\cos(Hr)-\cos(HR)}{H\sin(HR)}
       =\frac{\tan y}{H}\,\mathbb E\sum_j I_j z^j .}
$$
The flat limit is $\ell g/2=(R^2-r^2)/(2R)$. No starting radius enters the clock. Its variance stays finite throughout the open static domain. Indeed $z\cos(\pi/n)<1$ since $\cos^2 y>\cos(2y)>\cos(\pi/n)$. Thus $G(z^2)$ is finite. Grouping all pairs of occupied appointments by the earlier one, the restart property gives $\mathbb E Y(z)^2=G(z^2)(2G(z)-1)$. For $N$ independent accepted copies the mean has variance $\mathrm{Var}(Y)/N$.

[The calculation](local.py) rechecks every registered release layer. For each launch it solves first-step equations with an extra factor $z$ only upon a wrap of the list. It differentiates these equations at 1, recovers $u,v$ and predicts the separate weighted count using the determinant. The common trial calibration $\cos(H\ell)=24/25$ gives $z=50/49$ and $\tan y=1/7$, all rational. The centred six- and eight-interval readings are $G=73/23$ and $2352/527$, or $Hw=73/161$ and $336/527$. These are test settings. The same local histories admit any trial $H$ below the cutoff.

For the [static conformal first law](../../nesting/curvature/README.md) the bulk reading would be $2\pi\int w\,dE$ with independently identified physical stress, proper intervals and the corresponding modular normalization. This calculation supplies the kernel on the specified diameter conditional on that geometry. It gives neither the stress nor the fixed-volume area variation.

## A second reading that also works away from a diameter

On a round static slice suppose the conditional mean of the unit tangent vanishes at each chosen step length $L$. Write $g_i=\cos(Hr_i)$, $g_R=\cos(HR)>0$, and assume $\cos(HL)>0$. Spherical addition gives $\mathbb E[g_{\rm next}\mid i,L]=g_i\cos(HL)$. Holds have $L=0$. Stop at the boundary itself without overshoot. Then
$$
 U_i=\mathbb E_i\prod_{k<\tau}\sec(HL_k)=g_i/g_R,\qquad
 w_i=\cot(HR)(U_i-1)/H .
$$
For a finite Markov instrument require a reachable exit from every interior site. Weight its transition rows by the secants to obtain interior matrix $K$ and exit column $b$. Then $Kg+bg_R=g$. Scaling each transition $i\to j$ of this weighted matrix by $g_j/g_i$ gives an absorbing stochastic chain with the same support. Hence $\rho(K)<1$, justifying the positive series $(1-K)^{-1}b$ even with unbounded stopping time. At small $H$ this recovers $\mathbb E\sum L_k^2=R^2-r_i^2$. A finite chain with an off-centre chord needs an independent ball radius to convert the result.

For a diameter retain the separate left and right contributions $U_-,U_+$. Apply the same mean identity to sine of signed position as well as cosine. Squaring and adding gives the start-independent prediction
$$
 \cos^2(HR)=\frac{1-(U_+-U_-)^2}{4U_+U_-}.
$$
All 119 contact readings satisfy this and reproduce the local value of $Hw$ by independent exit equations.

## A drift control and a radial clock test on the guarded opening

Use [the verified guard](../metric/README.md). Add 1600534000 to $(C,A,B,D,E)=(731,730,777,782,733)$. The archived terminal letter is D. Fresh matched copies conditional on the zero strict field give each letter probability $1/4$. Park E and the exterior. Here the sites are **homes**, distinct from the preceding contact experiment.

At A or B choose a neighbour fairly using the side of an independent matched copy. Isolate this link and read the location after one comparison. Stop on C or D. The one-, two- and four-visit pulses have hop probabilities $1/2,1,0$ in both senses on all links. Using two visits everywhere leaves the marked exit means unchanged. Only the number of attempts changes. The four-visit pulse never exits.

Write $c=\cos(H\ell)$. A three-home centred cut gives $U=1/c$. Four homes give $U=1/(2c-1)$ since the hop count is geometric with exit probability $1/2$. This predicts a long-cut ratio from a short-cut calibration. Its second moment $1/(2c^2-1)$ is finite only for $c>1/\sqrt2$. At $c=4/5$ the A launch gives $(40/39,25/39)$ and B interchanges the two answers. Both give $\cos^2(HR)=81/250$. The variance is $50/63$. The mean missed beyond 40 hops is below $1.2\,10^{-8}$. Doubling exposure only to the right gives incompatible inferred squares $603/2000$ and $-63/4000$. Taking the measured single-link retention magnitude as a lapse ratio also fails. At $c=1/\sqrt2$ the outer ratio needs to be $2c-1=\sqrt2-1$, while the outer pulse retains $1/\sqrt2$.

**Independent optical check.** On new copies start at C or D. Keep the entire path active, repeating AB then the disjoint AC,BD. Mark the chosen home at its first reachable contact and ask for the signal at the sender on separate copies. For each sender the first joint detections at the three depths take $1,2,3$ additional sender visits with probabilities $1/8,1/32,1/64$. Each path link must transfer twice, and at either internal marker one further branch must hold. [The release replay](clock.py) checks the support and the marked probabilities.

Test a centred static proper diameter with equal home intervals. Radial light propagation integrates $ds/\cos(Hs)$. With $f(t)=\operatorname{atanh}\sin t$, $y=H\ell/2$, the outer to inner optical ratio is
$$
 \rho=\frac{f(3y)/f(y)-1}{2}>1\quad(H>0).
$$
The outer interval has larger integrand everywhere except the common endpoint. In units of the inner optical interval the three ranges are $\rho,\rho+1,2\rho+1$.

* For one sender, arbitrary additive clock offset, positive scale and common marker delay, the least maximum deviation from $1,2,3$ is $(\rho-1)/(2(\rho+1))$. The middle reading must interpolate the outer two with weights $\rho:1$. The bound is attained with scale $2/(\rho+1)$ and additive offset minus the bound.
* Allow independent positive scales $s_i$ and nonnegative station delays $a_i,b_j$, predicting $T_{ij}=a_i+s_i(L_{ij}+b_j)$. Use both senders. Add the mid-minus-near increments divided by the respective scales. The marker delays cancel, giving 2. With maximum error $\epsilon<1/2$ this implies $(1-2\epsilon)\sum_i1/s_i\le2$. The near readings require $(1+\epsilon)\sum_i1/s_i\ge2\rho$. Thus $\epsilon\ge(\rho-1)/(1+2\rho)$. Equality uses zero delays, both scales $1-2\epsilon$, predicting $1+\epsilon,2-\epsilon,3$.

At $c=4/5$ the two bounds are **0.060763** and **0.077864** sender visits. At $c=1/\sqrt2$ they are **0.100415** and **0.125486**. A half-visit timing uncertainty admits both alternatives. Allow both signed origins and variable marker delays and every $\rho$ passes exactly by taking unit scales, $a_i=2(1-\rho)$, $b_A=b_B=\rho-1$, $b_C=b_D=0$. A physical optical calibration must address this ambiguity. The native exchange support alone gives no light speed or proper time.

## Replay from RER

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.meanexit.clock
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/meanexit
```
