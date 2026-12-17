# Displaced balls from the signed visits

[Prediction and source calibration](README.md#conditional-fixed-volume-reading) · [replay](displaced.py) · [results](displaced.json) · [tests](test_displaced.py)

**Result.** The recovered field gives the predicted displaced-ball integrals in the angular refinement limit. The rim alone has the opposite sign at the positive source. At order 32 the inferred fixed-volume contraction is still less than half the limit at aperture $\pi/8$. A second aperture and an empty displaced region discriminate that finite response from a local source. A cap-count identity makes the integrated rim accessible without any trajectory landing exactly on it.

## 2a · A check on the original proposals

Use [the same Level 202 v5 registration](README.md#2a--what-the-observers-read), fork 204 and the same eight homes D, B, A, C, X, Z, U and T. The replay verifies the opening, the matched sign programs, and the [skywalk receipt](receipt.json) with SHA-256 `decf877486a45e1c124d59c0e476e4013478a64448cb04711c9afce2b6da7fec`. All five admitted counts and their signed $x,xy$ means must reproduce. Each step counts a marked comparison. Matched clock pilots and sign pilots are distinct. The follow-ups are simulated. Only the opening is an archived primary.

Let $y=(M,v)$ be the admitted report, normalized to length one **after** the original ticket has been evaluated. Put
$$
 c(t)=(\cos t,\sin t/\sqrt2,\sin t/\sqrt2,0),\quad
 A=c(\pi/4),\quad B=c(-\pi/4),\quad N_0=1/\sqrt2.
$$
Here $A,B$ denote positions in the statistical chart. The source derivative per unit transfer is $\sigma=(\delta_A-\delta_B)/2$. Its odd reflection in the equator is positive at $A,-A$ and negative at $B,-B$. Only even spherical degrees survive. The cap test is $c(t)\cdot y>\cos s$. These apertures were withheld from the Green construction. The replay is a new analysis of the same trials.

**Count check.** At order two, the ideal one-step density relative to the equilibrium $d\pi_*$ is $1+u\cdot v$, by expanding the ticket. Since $\int v_i v_j\,d\pi_*=\delta_{ij}/6$, the signed distribution after one step decays by $1/6$ per further step. Thus one cap reading at $s_*=\pi/5$ suffices for the normalized cumulative volume $V_2$ below,
$$
 V_2(s_*)=\frac35\,\sigma Q_2[{\bf1}_{\mathrm{cap}(s_*)}/M].
$$
At $A$ the cap contains 6,318 of 27,445 admissions from plus and 2,839 of 27,434 from minus. The clock-weighted estimate is .059993 against .059166. At this order $V_2(s)$ is proportional to $p(s)=4\sin^3s\cos s$ at each centre. It predicts the contraction $D_2(R)=\tan R\,p(R)V_2(s_*)/p(s_*)$.

| Centre and aperture | Single cap estimate | Simultaneous 99% sampling radius | Ideal order two |
|---|---:|---:|---:|
| $A,\pi/8$ | .007832 | .005893 | .007723 |
| $B,\pi/8$ | −.007735 | .005893 | −.007723 |
| $A,\pi/6$ | .022823 | .017172 | .022508 |
| $B,\pi/6$ | −.022541 | .017172 | −.022508 |
| Origin, $\pi/3$ | .003034 | .029884 | 0 |
| $c(\pi/12),\pi/8$ | .003961 | .001465 | .003862 |

For each arm conditional on its admit count $n$, the sample score lies in $[0,1/\cos(|t|+s_*)]$. Use the bounded-mean radius $\sqrt{\log(2000)/(2n)}/\cos(|t|+s_*)$ per arm, union over the two arms and five centres, and propagate the earlier linear factors. This accounts for sampling about the finite pilot expectation. Shared proposals need no independence between arms for this bound. Pilot calibration, finite mixing and the conditional physical interpretation remain separate. The two apertures use the same underlying count.

**All five orders.** For an independent angular score, project the first admitted report on each equator-odd, antipodally even mode. Continue that mode with the multiplier $1/[m(1-\rho_k)]$, summing the geometric series **from the first report**. In the formulas below replace
$$
 \frac{2g_k}{\pi N_0}
 \big[U_{k-1}(c\cdot A)-U_{k-1}(c\cdot B)\big]
 \quad\text{by the half-difference of empirical means of}\quad
 \frac{2[U_{k-1}(c\cdot y)-U_{k-1}(c\cdot\bar y)]}{\pi M m(1-\rho_k)},
$$
where $\bar y=(-M,v)$. This follows by projecting the full harmonic kernel onto the odd subspace. It uses the same first-hop outcomes, with a different detector from the cap count. The continuation uses the ideal mixing transfer, so it tests the first admitted distribution and its angular recovery. It does not observe later trajectories directly.

| $m$ | Replayed $A,\pi/8$ | Paired SE | Angular prediction | Fair Z control | Replayed $A,\pi/6$ | Angular prediction |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | .007717 | .000090 | .007723 | .000074 | .022490 | .022508 |
| 4 | .012587 | .000259 | .012531 | −.000114 | .036273 | .036126 |
| 8 | .019707 | .001000 | .020733 | .000185 | .055101 | .056677 |
| 16 | .035528 | .001530 | .037863 | −.001056 | .089957 | .091858 |
| 32 | .065521 | .002181 | .067172 | −.002762 | .134953 | .135259 |

The estimated standard error uses one cluster per proposed word, including both admissions and their separate estimated means and rates. The control randomizes the terminal high bit by a fair Z phase. It preserves every radius and changes the sign of this score on every flipped trial. The zero at the origin is built into this angular projection. The unprojected cap count above provides its independent check.

## 2b · Recover the rim and volume separately

Take the conformal response $h_m$ from [the post-launch visits](README.md#all-angular-modes-including-the-two-localized-sources). Let $\overline h_m(s)$ be its angular average at distance $s$ from $c(t)$ in the unit hemisphere. Define
$$
 B_m(R)=\sin^2R\,\overline h_m(R),\qquad
 V_m(R)=\int_0^R\sin^2s\,\overline h_m(s)\,ds,\qquad
 D_m(R)=3\cot R\,V_m(R)-B_m(R).
$$
The first two are the boundary and bulk integrals divided by $4\pi$. Under the common ruler premise $D_m=-\delta A|_V/(8\pi a^2)$.

For odd $k=3,5,\ldots,m+1$ write $U_{k-1}(\cos d)=\sin(kd)/\sin d$ with value $k$ at zero. Put
$$
 \rho_k=\prod_{j=1}^{k-2}\frac{m-j}{m+3+j},\qquad
 g_k=\frac{\rho_k}{m(1-\rho_k)},\qquad
 L_k=\frac{2g_k}{\pi N_0}
 \big[ U_{k-1}(c\cdot A)-U_{k-1}(c\cdot B) \big].
$$
The full sphere addition kernel at degree $k-1$ is $k U_{k-1}$ under normalized volume. Projecting the signed launches onto the odd basis gives the difference above, with even degrees retained. Averaging at fixed $s$ multiplies each kernel by $\sin(ks)/(k\sin s)$. Consequently
$$
 B_m=\sin R\sum_k L_k\sin(kR),\qquad
 V_m=\frac12\sum_k L_k
 \left[\frac{\sin((k-1)R)}{k-1}-\frac{\sin((k+1)R)}{k+1}\right].
$$
The script calculates these before evaluating any source-side prediction. Through order 128 it independently constructs the pointwise harmonics by the Chebyshev recurrence, integrates the polar direction by Gauss–Legendre quadrature and integrates distance separately. The azimuth drops out since both sources and every centre are coplanar. The two methods agree to $2\times10^{-11}$.

| $m$ at $A,\pi/8$ | Rim $B_m$ | Adjustment $3\cot R\,V_m$ | Net $D_m$ | $D_m(A,\pi/6)$ | $D_m(c(\pi/12),\pi/8)$ |
|---:|---:|---:|---:|---:|---:|
| 32 | .295671 | .362843 | .067172 | .135259 | .007563 |
| 1,024 | .287433 | .425788 | .138355 | .187950 | .000001 |
| 65,536 | .287019 | .427636 | .140616 | .189445 | <.000001 |
| Limit | .287013 | .427665 | .140652 | .189469 | 0 |

The $B$-centred results have the opposite signs. The origin-centred ball enclosing both launches has exactly zero at every order by reflection symmetry. The exterior control at $c(\pi/12)$ contains neither launch. It has a **nonzero** limiting rim .15090645 and an equal volume adjustment. A bare rim inference fails even there. Moving the same cap to $c(\pi/6)$ includes just the nearer source and yields .07769142. High orders above 32 are mathematical refinements of the ideal continuum proposal, with no claim of 65,536-fold experimental coincidences.

### A count-only boundary detector

The visit normalization gives the exact identity
$$
 V_m(s)=\frac1m\sum_{j\ge1}\sigma Q_m^j[{\bf1}_{\mathrm{cap}(s)}/M] .
$$
Indeed $h_m=(16/\pi)M\Psi_m$, $d\pi_*=M^2dV/(\pi^2/4)$ and $\Psi_m d\pi_*$ is the signed post-launch sum divided by $m$. A continuous trace need never occur as one outcome. For $k=2j+1$ the integral multiplying $L_k$, divided by $\sin 2s$, is
$$
 \frac{U_{j-1}(\cos 2s)}{4j}-\frac{U_j(\cos 2s)}{4(j+1)}.
$$
This polynomial vanishes at argument one. Hence $V_m(s)=p(s)P(\cos 2s)$ for a polynomial of degree at most $m/2-1$. Any $m/2$ distinct interior apertures determine it. Differentiate to obtain $B_m=V'_m$ and
$$
 D_m=p(R)\left[\tan R\,P(\cos 2R)+2\sin 2R\,P'(\cos 2R)\right].
$$
`finite_counts` withholds $R$, sums 256 powers directly and integrates the **interior only** of a shifted Chebyshev grid for every tested order through 32. This is an expectation calculation. The omitted visits contribute to each volume at most
$$
 \frac{4}{\pi N_0}\left(\frac s2-\frac{\sin 2s}{4}\right)
 \sum_k k^2 g_k\rho_k^{256}
$$
by $|U_{k-1}|\le k$. After multiplying by the sum of absolute interpolation weights the bound stays below $10^{-10}$ for every tested contraction. The same weight sum bounds amplification of count errors. It reaches 141.80 at $A,\pi/8$ for order 32. Accurate recovery from a finite noisy stream at that order needs a separate error budget.

### Trace convergence and a finite bound

A bulk $L^2$ limit alone cannot justify restricting the field to a surface. Here the angular spectrum gives a direct bound for the **integrated** trace. Put $d_k=k^2-4$, $a_k=d_k g_k$ on the retained odd wavenumbers and zero above. Then $1\ge a_3\ge a_5\ge\cdots$ and $a_k\to1$ for each fixed $k$ as $m$ increases. To see monotonicity, set $b_j=\prod_{i=1}^j(1+(3+2i)/(m-i))$. Then
$$
 \frac{1}{a_k}=
 \frac{\sum_{j=1}^{k-2}(3+2j)\,m b_{j-1}/(m-j)}
      {\sum_{j=1}^{k-2}(3+2j)} .
$$
The averaged entries increase in $j$. For each pole consider the **infinite** series with $g_k=1/d_k$. Write $T_j=\sum_{k\ge j,\ k\ \mathrm{odd}}1/d_k=(1/(j-2)+1/j)/4$. Apart from the common prefactor $2/(\pi N_0)$, tail bounds starting at odd $j$ are

| Pole distance $d$ from the chosen centre | Integrated trace | Interior |
|---|---:|---:|
| $0$ | $j/d_j$ | $j^2 T_j/(j^2-1)$ |
| $0<d<\pi$ | $\sin R\,T_j/\sin d$ | $j T_j/[(j^2-1)\sin d]$ |

For the first trace entry the partial sums of $\sin(kR)$ at odd spacing are bounded by $1/\sin R$. Sum by parts against decreasing $k/d_k$. All other entries follow by absolute values. The finite error is a mixture of these tails with weights $1-a_3,a_3-a_5,\ldots$ by telescoping. They sum to one and their mass leaves each finite set of indices. This proves convergence for every stated rim and gives the computable bounds `trace_bound`, `bulk_bound` and `contraction_bound` in the receipt. They are conservative analytic bounds evaluated in floating point.

### Independent limiting integral

The two-pole function $F(s)=\cos(2s)/\sin s$ has expansion
$$
 F(s)=\frac4\pi\sum_{k\ \mathrm{odd}}\frac{k}{k^2-4}\frac{\sin(ks)}{\sin s}
$$
by the sine coefficients of $\cos 2s$ on $(0,\pi)$. The degree-zero contributions cancel between the two poles. Thus the limiting field is $[F(s_A)-F(s_B)]/(2N_0)$. At source distance $d$ from the cap centre, integrate over the polar cosine. The mean of $F$ at distance $s$ from the centre is $\cos(\min(s,d))F(\max(s,d))$ by integrating $\cos(2z)$ between $|s-d|$ and $s+d$. The removable coincident-centre case follows by continuity for $s>0$. This calculation gives the same integrated trace as the spectral limit by the preceding tail bounds, or directly by integrating the sine series over the polar angle.

Splitting the volume at $s=d$ uses the primitives $\sin^3s/3$ and $\cos s-2\cos^3s/3$. Subtracting the resulting boundary term gives $(\cos d-\cos R)_+/\sin R$ per pole. Hence
$$
 D_\infty=
 \frac{(\cos(t-\pi/4)-\cos R)_+-(\cos(t+\pi/4)-\cos R)_+}
 {2N_0\sin R}.
$$
This recovers the separately predicted source weight. At $A,\pi/8$ the linear contribution for transfer $1/16$ is .00879077. The point launches are understood after first variation, or by smooth concentration with the rim away from the launches.

**Scope.** The observation is a marked signed count and the proof gives a statistical fixed-volume comparison. To infer a proper area, it remains necessary that an independent common ruler respond with the calibrated conformal factor and that the signed activation measure the same physical stress in the stated units. This test does not identify those premises or a full tensor law.

## Replay

From the repository root, run the following commands. Add `--write` to the first command to regenerate the receipt.

```sh
mod=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skywalk
.venv/bin/python -B -W error -m "$mod.displaced"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skywalk/test_displaced.py
```
