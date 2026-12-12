# The clock of a magnetic interval and the clock of the source

**An ordered two-time measurement recovers the signed source during the magnetic survey.** Independently, the undriven magnetic records on a long interval select a thermal clock with central inverse temperature $\pi R/c$. Multiplying the local source frequency by this calibration gives the central ball coefficient. A direct thermal detector on the actual activation sequence gives a smaller entropy slope. The difference matters for identifying which records enter the regional first law.

[Two-radius subtraction](PAIR.md) · [Experiment](clock.py) · [Simulated readings](readings.json) · [Independent checks](test_clock.py) · [Source calibration](../stress/NOTE.md) · [Small-ball requirement](../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

## Two faces and one owner

Use the [stationary source and its matched transfer](../stress/NOTE.md#a-stationary-transfer-with-identical-addresses) and the same weak exposures on all 37 contacts as the [magnetic comparison](../../dual/NOTE.md). Keep free field comparisons between pulses. Let $t$ be the local count from enrolment, paired by c3, and $\epsilon A(t)$ the cumulative exposure before reading $t$. At band 32, $A(t+1)-A(t)$ is the smooth window at $tc/64$, with $c=1/\sqrt6$ in regular face pitches per comparison.

Average the magnetic fluxes divided by $\kappa$ on the two faces meeting edge 01. Call this $B$. Owner 0 supplies the sign $Z$, positive for a lower and negative otherwise. Compare $B$ and $ZB$ on fresh copies. For $X$ equal to either, use the ordered correlation $C_X(t,u)=\langle X(t)X(u)\rangle$. This requires the symmetric correlation and the signed response. For $t>u$, a weak pointer at $u$ and the later report measure the symmetric part. A small unitary $\exp[-i\alpha X(u)]$ gives twice the imaginary part in the derivative of the later mean. These quadrature operations are instrument assumptions. A passive list of sharp values at different times would not supply this comparison.

**Finite insertion identity.** At zero rate both readings are the same $C$. At fixed finite times,
$$
 \left.\partial_\epsilon(C_{ZB}-C_B)(t,u)\right|_0
   = iD[A(t)-A(u)]\,C(t,u).
$$
Here $D$ is the independently measured [dipole work](../NOTE.md). For $t>u$, earlier insertions cancel because $Z^2=I$ and the free step preserves the sign. An insertion between reports leaves
$-i\langle B(t)(Z H Z-H)(j)B(u)\rangle$
times the slot weight, with $H$ the sum of odd exchange generators. Neither report changes a stock. A single hop outside the opening words therefore cannot interfere. Of all retained swaps, only 01 changes this sign. On it $Z H Z-H$ is the dressed swap. The opening prices agree, so there is no additional longitudinal phase.

The face sum is even under reflection exchanging the two faces. The transverse write of 01 is odd. Their contraction vanishes at **every** free lag. In a coherent displacement between the two flux reports, both contractions onto the kick therefore vanish, leaving the blank correlation times the single-hop visibility. The swap mean is $2F\rho_{21}=-D$ on these modes, where $\rho$ uses charge sectors $ac,ad,bd$ in that order. Reversing time order gives the conjugate identity. The [tests](test_clock.py) check these contractions in a periodic regulator. A single face instead retains a nonzero extra term.

Thus the local phase per activated slot gives $-0.546957,0,+0.546957$ on low, middle and high. On high minus the mixture with identical addresses it changes by $0.686765=\Delta W$. This argument differentiates the full law at zero before taking any range limit. It uses no stationary projection of the driven history.

## Which clock makes the undriven line stationary?

On a large planar chart, let the time interval be $(-L,L)$ in local counts, $L=R/c$. In Fourier coordinates $u,v$ set $\lambda=6-2\cos u-2\cos v-2\cos(u-v)$, $\Omega=\sqrt{\lambda(1-\lambda/36)}$ and $\theta=2\arcsin(\sqrt\lambda/6)$. The c5 correlation has weight $\cos^2(u/2)\lambda/(36\Omega)$ on $e^{-i\theta(t-t')}$. The planar density near $\theta=0$ is a positive constant times $\theta^2(1+O(\theta^2))$. Indeed the small-momentum area contributes one power and $\lambda/\Omega$ the other. For smooth pulses on the scale $L$ only these frequencies survive after normalization. Repeated summation by parts gives decay faster than any power of $L\theta$ away from zero and there is no second zero on the reciprocal torus.

Consequently the continuum two-point kernel is proportional to $2i/(t-t'-i0)^3$, the integral of $\omega^2e^{-i\omega(t-t')}$ on the positive half-line. Seek an increasing coordinate $s$ covering the interval with both ends at infinite clock reading. Local normalization of the short-distance singularity gives each report weight $(dt/ds)^{3/2}$. Stationarity now forces
$$
  \frac{\sqrt{t'(s)t'(s')}}{t(s)-t(s')}
$$
to depend only on the difference. Ratios of four such factors show that translations preserve every cross ratio of the four times. The image of any three times fixes one fractional linear map, and conservation of their cross ratio with a fourth fixes that image too. The maps preserve the two endpoints, hence act by positive dilations of $(L+t)/(L-t)$. This fixes the interval clock up to scale and origin. Choose $s=\log[(L+t)/(L-t)]$.

The normalized correlation is now proportional to $2i/[2\sinh((s-s'-i0)/2)]^3$. Continuing through the lower strip of width $2\pi$ gives the reversed order on its other boundary. Equivalently its Fourier power is proportional to
$$
 G(\nu)=\frac{\nu^2+1/4}{1+\exp(-2\pi\nu)}.
$$
For instance, the pole at zero contributes the quadratic numerator by the residue of the cubic pole and its simple term, and the shifted contour changes the sign and supplies the exponential. Thus $G(\nu)/G(-\nu)=\exp(2\pi\nu)$. This is the KMS detailed-balance test on this Gaussian line. The centre has $dt/ds=L/2$. Any constant rescaling of $s$ cancels in the product with inverse temperature.

For intervals extending $L_-,L_+$ comparisons to either side of the event, the same argument gives the central conversion
$$
 2\pi\frac{dt}{ds}\bigg|_{\rm event}
 =2\pi\frac{L_-L_+}{L_-+L_+}
 =\frac{\pi}{c}(R-r^2/R)
$$
if $L_\pm=(R\pm r)/c$ are opposite radial exit times. This last correspondence is conditional. A stationary off-centre observer inside a common diamond generally has two **short** time margins. The two opposite exits cannot be substituted for those margins without a ray identification. At the centre there is no such difference. There the source phase derivative per slot is $D$ on the plateau, so the local product on matched openings is $\pi R\Delta W/c$. The measured centre and a local temperature alone do not establish that this product is a regional entropy derivative.

## Test the transfer with an ordinary detector

For real pulses $f_t$ and clock labels $a_t$, observers compare the directional powers
$$
 P_a(z)=\sum_{t,u} f_t f_u C(t,u)e^{iz(a_t-a_u)},\qquad
 b_a = 2P'_a(0)/P_a(0).
$$
This is a derivative of the log ratio of the two powers at opposite frequencies. With the actual activation labels $a=A$, the insertion identity measures $D P'_A(0)$ directly in the change of the zero-frequency power of the signed report relative to the bare one. No new source modulation is needed. Only derivatives are compared. At finite rate the tagged line need not be a translated blank line.

There is an explicit finite entropy interpretation. Use a three-label detector with the [measured adjacent exposure gaps](../stress/NOTE.md#recover-the-signed-term-with-a-charge-detector) $e_j$. Assign upward and downward transition rates proportional to $P_a(-\epsilon e_j)$ and $P_a(+\epsilon e_j)$ with a common normalization. At zero rate parameter the stationary probabilities are uniform. Pairwise balance on this chain fixes the ratios at other settings. For any small population transfer vector $v$ summing to zero,
$$
 \partial_\epsilon\partial_\tau H(p(\epsilon)+\tau v)|_{0,0}
  =-\sum_j v_j\partial_\epsilon\log p_j
  = b_a\sum_j E_j v_j .
$$
The tests reconstruct the probabilities and differentiate numerically on the matched transfer. This defines the entropy of a commissioned reversible detector. Equilibration of the source by these rates is a separate hypothesis.

Use intervals ending at the two magnetic waits, with $x=1+(t-T)/L$, $s=2\operatorname{atanh}x$ and $f_t=\sqrt{1-x^2}\exp[-s^2/(2w^2)]$ on $|x|<1$. This is a Gaussian test in $s$ on the normalized line, including the integration Jacobian. All three columns use identical records. The entries are $b_a/L$. The interval labels $Ls/2$ agree with the ordinary labels in rate at the centre.

| Radius | Wait | Width $w$ | Ordinary $t$ | Actual $A$ | Interval $Ls/2$ |
|---|---:|---:|---:|---:|---:|
| 42 | 334 | 2 | 1.92743 | 1.92742 | 2.58756 |
| 48 | 334 | 2 | 1.92724 | 1.92373 | 2.58781 |
| 55 | 334 | 2 | 1.92703 | 1.88777 | 2.58780 |
| 42 | 392 | 4 | 1.53540 | 1.53540 | 2.95922 |
| 55 | 392 | 4 | 1.51942 | 1.51905 | 2.96403 |

Across all [18 comparisons](readings.json) the largest change between two spectral regulators is below 0.0009. These are simulated ensemble powers. The [tests](test_clock.py) compare the frequency interpolation with direct ordered products on a small chart. This regulator comparison gives no finite-shot or infinite-plane error certificate.

**The clock distinction persists in the limit.** Remove the spatial regulator, then let $L$ grow at fixed pulse width, keeping the ramp and intervals in fixed proportion. In the interval coordinate the power convolves $G$ with a Gaussian of width proportional to $1/w$. Thus as $w$ increases the interval column approaches $G'(0)/G(0)=\pi$. The [integrals](clock.py) give 2.97196 at width 4 and 3.14088 at 64.

For ordinary time on a plateau any smooth real pulse with support in $(-L,L)$ gives instead
$$
 b_t=4\frac{\int_0^\infty \omega|\widehat f|^2\,d\omega}
               {\int_0^\infty \omega^2|\widehat f|^2\,d\omega}
 \le 4\frac{\|f\|_2}{\|f'\|_2}\le\frac{8L}{\pi}<\pi L.
$$
The equality follows by differentiating the frequency shift of the magnetic power and integrating by parts. The inequalities are Cauchy–Schwarz, Parseval and the first Dirichlet eigenvalue on that interval.

Even with the ramp, the actual column goes to zero for the specified widening pulses. In scaled time $x$ let $a=A/L$, so $|a'|\le1$. With $\mathcal H$ the Hilbert transform, Parseval on the positive-frequency half-line gives
$$
 |b_A|/L =
 4\left|\langle \mathcal H f',(af)'\rangle\right|/\|f'\|_2^2
 \le 4\left(\frac{\|f\|_2}{\|f'\|_2}
       +\frac{\|f'\|_1^2}{2\pi\|f'\|_2^2}\right).
$$
Indeed the $a'f$ term uses the isometry of $\mathcal H$. Symmetrizing the $af'$ term leaves the difference quotient $(a(x)-a(y))/(x-y)$ divided by $2\pi$, bounded in absolute value by $1/(2\pi)$. Here $\|f'\|_1=2$ by monotonicity on either side of the maximum and $\|f\|_2\le\sqrt2$. The derivative norm diverges because the limiting pulse $\sqrt{1-x^2}$ has non-square-integrable derivative, by pointwise convergence of the derivatives and Fatou's lemma. This limit takes the weak derivative first.

The thermal normalization and the local source phase therefore coexist on the same observer interface. A detector keeping ordinary exposure throughout the interval does not acquire the corresponding entropy. A gravity inference would still need the modular action on the common source records, proper ball identification and fixed-volume stationarity. The bounds concern this magnetic line and this detector.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond
python3 -B -W error -m "$p.clock" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/source/diamond
~~~
