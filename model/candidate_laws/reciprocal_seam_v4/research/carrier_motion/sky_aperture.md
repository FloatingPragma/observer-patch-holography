# Can one signed transfer supply the two sky quadratures?

[Spacetime paper, Proposition N.105](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=298)

**The six electric readings exclude a local passive explanation of the required sines.** On the observed PV transfer, no common stationary positive filter whose imaginary response uses only those instantaneous taps can give either sine. With an arbitrary passive exterior, an aperture that uses additional directions and reproduces the two core quadratures can capture less than .48 of a reference response of 2. Including the coplanar receiver X reduces that ceiling to .40. This is a bound on a specified current normalization. A small cap, a more general detector or an actively translated test remains possible.

[Counts and sums](sky_aperture_tapes.json) · [Reader](sky_aperture.py) · [Result](sky_aperture.json) · [Independent tests](test_sky_aperture.py) · [Scalar identities](SkyAperture.lean) · [Spatial prediction](sky_frame.json) · [Two-clock survey](joint_passage.md) · [Catalogue comparison on another patch](sky_modes.md)

## 2a · A signed impulse at the same six stations

Release `20261203-electric-seams-v1`, Level 202, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [surface survey](phase_chart.json) supplies the signed contacts, face areas and locations. The Collider generator `science/paired_space/sky_aperture_tapes.py` checks the mounted manifest and rebuilds the support. All transfers and detector records here are simulated follow-ups. The transfer is distinct from both the double in the `r13952` catalogue and the two freely split mobile launches in [the joint passage](joint_passage.md).

Use the held positive colour, two held spectators and one balancing lower through H of that survey. Retain the same two guard groups. Compare a single booked P to V exchange against keeping the colour at P. Its outgoing electric shift is $-1$ at P by `swap_term(1,0)`. Start with equal magnetic preparations and hold all charges thereafter. Reverse the transfer from V in a separate comparison, and compare two P holds as a blank. Each repetition carries one transfer on one patch.

Use outgoing port 2 or minus outgoing port 1. Their three-colour projectors are conjugates, so the orientation is fixed before examining the impulse. Identifying these local tests as translations of one bulk electric test is an additional hypothesis. P and V compare one seam from opposite ends, as do W and Z.

| Local record | Holder | Signed port | First measured increment, times nine |
| --- | ---: | ---: | ---: |
| P | 1549354416 | +2 | 2.0000002 |
| V | 1549354372 | −1 | 2.0000001 |
| W | 1549354392 | −1 | .0000001 |
| Z | 1549354395 | +2 | .0000003 |
| T | 1549365880 | −1 | −1.0000001 |
| X | 1549365832 | +2 | .0000003 |

Take one record per continuing field write after the exchange or corresponding hold. Matched initial records and four further matched writes, identical preparations across repetitions, stable two-quadrature references and the first unwrapped phase branch are supplied. No conversion from these local stops to a common elapsed time, inverse length or period in seconds is used. Each measurement is on a fresh copy. With independent initial Gaussian canonical coordinates of variance nine, the characteristic meter has visibility $\exp(-\operatorname{Var}(E)/128)$ at angle $1/8$. The generator propagates the test backwards to get the variances and means. Through the four measured writes every propagated test stays inside the survey. The complex sign mean is $Z=(2p-1)+i(2q-1)$. Use $8\arg(Z_{\rm after}/Z_{\rm hold})$ for the recovered seam difference. The common visibility and phase offset cancel.

Each sign uses 256 binomial batches of $2^{50}$ trials. For $N=2^{58}$ and 300 recorded means the simultaneous sign radius is $\epsilon=\sqrt{2\log(600/10^{-6})/N}+2\cdot10^{-13}$, including probability rounding. The least observed visibility exceeds .82465. A disk about each complex observation gives phase radius $\arcsin(\sqrt2\epsilon/\min |Z|)$. Multiplying by $4\cdot8\cdot9$ accounts for two trials at each of two stops, angle and normalization. The resulting radius is below $5.85\cdot10^{-6}$ at joint risk $10^{-6}$. Forward, reversed and blank records agree with the corresponding deterministic predictions within $9\cdot10^{-7}$. These are synthetic statistics of the specified meter.

## 2a · A test that survives uncertainty and an unknown exterior

Write $C$ for oriented seam incidence on faces, $D$ for face areas and $K=D^{-1/2}C^\top C D^{-1/2}$. For the four oriented seam selectors $r_b$ define $b=D^{-1/2}C^\top r_b$ in the order $a,w,t,x$ for P,W,T,X. In face indices starting at zero they are
$$
 e_1-e_2,\qquad e_0-e_3/\sqrt3,\qquad
 e_2-e_{16}/\sqrt2,\qquad e_4/\sqrt2-e_5.
$$
For the pulse minus the parked arm the initial electric difference is $-r_a$. Apply
$$
 \Phi_n=\Phi_{n-1}-C^\top E_{n-1}/3,\qquad
 E_n=E_{n-1}+CD^{-1}\Phi_n/3.
$$
Thus $D^{-1/2}\Phi_n=S_n(K)a/3$, where $S_0=0$, $S_1=I$, $S_{n+1}=(2I-K/9)S_n-S_{n-1}$. The readings are
$$
 H_{nb}=9r_b^\top(E_n-E_{n-1})=b^\top S_n(K)a .
$$
Use rows one to four. The rounded measured matrix has inverse infinity norm below 26600 by exact rational elimination in [the reader](sky_aperture.py). Entry errors including rounding are below $6\cdot10^{-6}$. Since $26600\cdot4\cdot6\cdot10^{-6}<.639$, every matrix in that error interval has full rank. A second test uses its smallest singular value.

**Class tested.** Write the common gate on the positive-frequency amplitudes as $0\le G\le I$, $GK=KG$, and the complex cross responses as $z_b=b^\top Ga$, $A=z_a>0$. Use the first-increment normalization. At angle $\theta=\arccos(1-\lambda/18)$, $S_n=\sin(n\theta)/\sin\theta$. The full first-increment reference is consequently $a^\top a=2$. The native sine coefficient is multiplied by $\sin\theta$ in these units. This fixes the scale of the contraction bound. It is neither a fraction of radiant energy nor a measured bulk solid angle.

For example an isometry intertwining the free positive-frequency shift with a larger collection of angular currents compresses a positive frequency-preserving cut to such a $G$. The cosine of the shift determines $K$. The test uses the same gate at every receiver. Active phases depending on the receiver, a combination with a different type of field meter and nonstationary comparisons require separate calculations.

Write $Ga=u+iv$ for real $u,v$. Every real polynomial $p$ has $p(K)G$ self-adjoint. Hence $p(K)a\perp v$. If $v=\sum c_b b$ uses just the instantaneous tap span then $Hc=0$. **The measured rank forces $v=0$ on any real passive continuation preserving these four records.** Output at four taps alone does not imply the span premise. A gate involving other directions can hide components orthogonal to the taps. At zero relative phase the sines in the stated class vanish. For equal translated norms, a separate phase error of at most .1 changes either by at most $.1A$ by Cauchy. Even allowing a further $.1A$ leakage gives $.2A$, below the required $.61A$.

## 2b · How much can additional directions carry?

Retain the measured neighbourhood through four face multiplications. No clamped outer boundary or simple spectrum is required. For
$$
 1000p(s)=2134-5604s-806s^2+799s^3+152s^4
$$
the local residual satisfies
$$
 \|4w+5t-p(K-6I)a\|^2=
 \frac{230343113929848683}{6998400000000000}<32.92.
$$
The coefficients are rounded from a least-squares approximation. Any polynomial giving the inequality suffices. The rational check uses $\sqrt D$ times the vectors, multiplying by $C^\top C D^{-1}-6I$. The independent check accumulates single seams. No application reaches an unknown input face.

Assume $z_b$ gives the core of the [surface translation test](sky_frame.py) on the measured common side, including its phase interval, before adding leakage. The intervals at W and T imply aligned imaginary parts at least $.910A$ and $.719A$. Therefore
$$
 7.235A\le |(4w+5t)^\top v|\le\sqrt{32.92}\|v\|,\qquad
 \|u\|^2+\|v\|^2\le A,\qquad \|u\|^2\ge A^2/2 .
$$
These give $A\le .478453$. At X the in-plane radius is below 1.702. The maximum absolute phase is $3.1(.1)(1.702)+.1$, so the translated cosine exceeds $.80A$. Since $x\perp a$ and $\|x\|^2=3/2$, the lower bound for $\|u\|^2$ increases by $(.80A)^2/(3/2)$. This gives $A\le .397340$. Neither inference assumes the change in the electric records propagates at a known speed. The phase intervals are hypotheses to test.

**A prediction for an additional detector.** Let $F=K-6I$. Form the fixed response
$
 r=(32F^2-45F)a-(509a+323w+410t)/12 .
$
The rational calculation gives $r\perp a,w,t,x$ and $\|r\|^2=6442759/240$. Any proposed passive sorting that obtains both core sines must give the **opposite** sine at $r/\|r\|$, of magnitude at least
$
 \frac{323(.910)+410(.719)}{12\|r\|}A>.299A.
$
Indeed the polynomial term pairs to zero with $v$. Thus $\|v_{\perp}\|>.299A$ is necessary outside the four-tap span. The detector can be formed from surface records. Starting at the PV selector, multiplying its seam weights by $CD^{-1}C^\top-6I$ realizes each multiplication by $F$ on the associated face vector. Only two neighbourhood expansions are needed. The [independent implementation](test_sky_aperture.py) uses 71 seams with normalized absolute weight sum below 21.39. If every contributing sine has absolute error at most $e$ in common units, this adds at most $21.39 e$ to the error. This is a prediction conditional on a measured common aperture, with the gain of the extra linear combination requiring calibration.

## Controls on prepared boundaries

**Six larger clamps.** Freeze the magnetic change beyond each specified ring. Keep boundary seams with the one active incidence. The retained components meet a held edge, so $K$ is positive definite. Squaring a difference costs at most twice the sum of the two squares and each face has degree at most six times its area, giving $K\le12I$. Write $L=D^{-1}C^\top C$ and $f=D^{-1/2}a$. The determinants of $[f,Lf,\ldots,L^{m-1}f]$ for $m=6,19,44,94,143,202$ are $187243,28980,448839,37567,656090,345417$ modulo 1000003. All denominators are units. A second check uses a different prime. Conjugating by $\sqrt D$ proves cyclicity, so $v=0$ for every such gate, including complex angular cuts. These finite clamps have no uniform spectral separation result under refinement.

**A smaller positive control.** Hold all but the first three faces. Here $K=7I-\mathbf1\mathbf1^\top$. The eigenvalue seven has a two-plane with real projection $Q$. Its orthonormal axes are $e=a/\sqrt2$ and $f=Qw/\sqrt{2/3}$. A projector onto $(e+if)/\sqrt2$ is positive and stationary. The oriented complex aperture is supplied. It gives $z_w/A=i/\sqrt3$ and $z_t/A=-1/2-i/(2\sqrt3)$. The opposite aperture conjugates both. Within this plane $Q(2t+a+w)=0$, so the two sines necessarily have opposite signs or both vanish. Three faces are minimal for a repeated eigenvalue among connected retained subsets. One has a single line and two coupled faces have a nonzero off-diagonal. This checks sensitivity to imaginary response without claiming natural incidence.

**A misleading beat.** On the 202-face clamp, accumulate ideal sine sums for 8192 writes of one forward impulse at all four taps. Invert the common temporal Gram matrix with numerical extremal eigenvalues .1044 and .8918. The coefficients agree with the independent spatial expansion within $10^{-9}$ and predict eight further reserved increments within $10^{-8}$. This calculation assumes ideal resolution well beyond the four count measurements.

With real coefficients $d_{bj}$, form the analytic ratio
$$
 \frac{d_{bi}+e^{-in(\theta_j-\theta_i)}d_{bj}}
 {d_{ai}+e^{-in(\theta_j-\theta_i)}d_{aj}} .
$$
Scan the first 1024 epochs, gaps up to .02 radians per write, frequency ratio up to $31/29$, P visibility above a quarter of the two-line maximum. Of 1549 candidate pairs select the one minimizing distance of the T ratio to $i$. This retrospective selection uses P and T alone. The chosen lines 51 and 55 in zero-based increasing order give the following results.

| Write | T | W | X |
| --- | --- | --- | --- |
| 936 | .001 + 1.001i | 1.833 + 1.073i | −.639 − 1.455i |
| 1143 | .085 − .930i | 1.922 − .997i | −.760 + 1.352i |

Both initial sines would pass a sign and interval check alone. At W the real part exceeds the entire core amplitude even with a further .10 allowance on the cosine. X fails the coplanar test. Both sines reverse half a beat later. Mixing signed frequencies is a different operation from the common stationary aperture.

**Open comparison.** Measure a current involving directions beyond the local tap span, or identify a separately calibrated translation operation. Register the corresponding clock phases and physical wave number independently. Test both quadratures at W, T and X against a fixed phase prediction. The present exclusion applies to this passive aperture and source. It gives no substrate persistence result or general obstruction to a Maxwell reconstruction.

## Reproduction

From the repository root use the local Python environment. Regenerating the Collider receipt also requires the mounted manifest.

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/sky_aperture_tapes.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.sky_aperture
.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_sky_aperture.py
```

