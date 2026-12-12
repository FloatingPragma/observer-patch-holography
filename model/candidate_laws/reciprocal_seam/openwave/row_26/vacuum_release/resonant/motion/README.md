# Does a persistent source energy give a steady pull?

**The higher-energy preparation produces an inward response at first contact at each of three stations. It later reverses.** At twelve field records face 9 registers an outward change while faces 43 and 21 register inward changes. The source work can persist for an unknown number of field steps before the experiment. Averaging the *subsequent* wait between the two releases gives exactly zero contrast at the order measured. With two independently resonant bodies, placing either near the other also removes their exact isolated resonances on this chart.

[Observer predictions](readings.json) · [Field and motion](release.py) · [Longitudinal gaps](certificate.py) · [Checks](test_motion.py) · [Source preparation](../DESIGN.md)

## One energy difference and the same moving probe

Use the fully enrolled Level 4 chart of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The wiring is archived. The releases are commissioned predictions. All charges are in thirds.

* At pentagon 0 leave owner 0 vacant. Put three distinct colours at 256, 768, 1024 and the weak lower at 512. The two words $L,R$ differ by exchanging 512 and 768 with electric write $u=+4$ from 512 to 768. The [reflection and source-shell check](../shell.py) gives equal isolated minimum longitudinal energies. Prepare $(L+sR)/\sqrt2$ with the c5 radiation vacuum in each word and $|s|=1$. With material held this preparation can wait through any number of field steps up to a common phase.
* On fresh copies read the odd exchange probability on that edge. Its mean is $(1-G\operatorname{Re}s)/2$, where $G=0.9620856$ is the vacuum overlap of the four-unit crossing. All other contact means and field energy agree between $s=+1$ and $s=-1$. Their total work difference in exchange units is $G$. Both use the same stocks, positions, total load and compensators.
* **After the initial wait**, add the [neutral mobile star](../../composite/README.md) at each outer face in turn, including all six centre choices. Use the positive compact preparation with $\eta=1/33$, $Z=1+6\eta^2$. The probe supplies its own compensators. Its initial radial work curvature under a centroid impulse is $\eta/(16 Z)>0$. This includes internal polarization. An isolated stationary body with calibrated translational mass has not been identified.
* Release all matter contacts for exposure $a$, advance the free field for $n$ records with stocks held, then release all matter contacts for exposure $b$. Owners 57, 53 and 228 on faces 9, 43 and 21 collect their respective occupancy centroids. Count positions within three hops of the probe centre relative to that centre and divide by four. All probe exits relevant to this order are included. No field readings are selected. The two exposures use the unit-gap hand. The wait counts local c3 comparisons. These controls do not establish a proper-time interval.
* Compare $-s$ against $s$. Measure the coefficient $C_n$ of $ab$ in the **inward** displacement difference, averaging over the six centres. Equivalently take the first derivative of the second window’s initial velocity with respect to the first exposure at zero. The direct source comparison alone has no probe contrast at either first derivative. This test predicts a mixed derivative of ensemble means. It does not give a finite-dwell shift, experimental resolution or a gravitational acceleration in physical units.

| Receiving face | Developed range | First record | $C_n$ at first record | $C_{12}$ | $C_{16}$ |
|---|---:|---:|---:|---:|---:|
| 9 | $2\sqrt3$ | 4 | $6.98\,10^{-12}$ | $-1.45\,10^{-9}$ | $4.80\,10^{-9}$ |
| 43 | $3\sqrt3$ | 6 | $1.49\,10^{-13}$ | $1.59\,10^{-9}$ | $-9.32\,10^{-10}$ |
| 21 | $4\sqrt3$ | 8 | $5.03\,10^{-15}$ | $2.58\,10^{-11}$ | $1.09\,10^{-9}$ |

The main comparison uses $s=1$. Scan every integer wait from zero through 48. Of those, 21 give a strictly inward contrast at all three stations. Even selecting the most favourable wait, 27, the largest $R^2 C_n/G$ exceeds the smallest by a factor of 1.224. With the five cyclic orientations of the source averaged equally, 40 waits give three positive values and the best factor is 2.577 at wait 14. These are exploratory comparisons in the stated screen ruler. No inverse-square constant is inferred.

**Controls.** The two current preparations $s=\pm i$ have equal exchange work. Their radial difference cancels by reflection for the original orientation. Rotate the hole one place to 256 and compare the same two phases on the corresponding bond from 768 to 1024. The difference at face 9 after twelve records is $-4.884\,10^{-5}$. Reflection to the other side reverses this signal. The equal-work control can move the probe much more than the work switch. The receipt lists the distinct orientations in order of zero, one and two rotations for the work switch, one and two for the current switch. The reflected data are checked separately. Changing the sign of all six probe exit amplitudes reverses both responses.

## How a source phase reaches the receiver

Use the [advancing-field overlap convention](../../composite/field_release/README.md#the-retarded-comparison). Denote a signed probe write by $v$, one negative electric unit on its outward bond. Its spatial hop projected outward from the pole is $d_v$. Write $P_L$ for longitudinal projection and $\ell_L,\ell_R$ for the minimum fields of the source. The probe's bare star contributes a gradient zero on every exit. With $T_n$ the sum of electric responses to an initial write at records $0,\ldots,n-1$, define
$$
 P=\frac{v^\top T_n v}{108}+\frac{n v^\top(\ell_L+\ell_R)}{108},
 \qquad X=\frac{v^\top T_n u}{54}.
$$
For the [signed mode rows](../../README.md#predicting-a-displacement-from-two-paths) let $U=D(u)/6$, $V=D(v)/6$. Products below are summed over modes with turn $\theta$.
$$
 Y=\sum UV(1-\cos n\theta),\quad W=\sum UV\sin n\theta,\quad
 F=\exp\!\left[\sum V^2(\cos n\theta-1)\right],\quad G=e^{-\|U\|^2/2}.
$$
The direct c2 calculation checks $X=n v^\top P_Lu/54+2W$. In particular $X=0$ until an electric signal can reach the exit. The overlap $Y$ alone need not vanish then.

Only the nominated source swap connects $L$ and $R$ in the first derivative. An alternative swap to the other hole position has no matching source word on the opposite leg. Probe exchanges in the first window with no source exchange also leave orthogonal source words. In a final $R$ word, the two interfering histories of the source therefore have radiative displacements $0,U$ before the wait. In a final $L$ word they have $0,-U$. The amplitude for one prescribed swap is $ia/2$ to first order.

For clarity, take a probe contribution with its exit write in the ket before the wait and in the bra afterwards. The radiative operator on the initial source field is a displacement $D_{\rm Weyl}(w)$ with $w=(1-e^{in\theta})V$, multiplied by the vacuum-independent crossing phase. For real source displacements $\alpha,\beta$ its matrix element from $\alpha$ to $\beta$, divided by the vacuum matrix element, is
$$
 \exp[-\|\alpha-\beta\|^2/2+w\cdot\beta-\bar w\cdot\alpha].
$$
In final word $R$ the first derivative for sign $s$ contributes
$$
 \tfrac i4 FG e^{-i(P+X/2)}
       (\bar s e^{-Y}-s e^Y).
$$
In $L$ reverse the bracket and replace $+X/2$ by $-X/2$. The static phase difference between the two final source words is essential. Taking the difference of signs and the negative imaginary part for the inward current gives, before the six-centre average,
$$
 C_n(s)=\frac{\eta G}{2Z}\sum_v d_v F\sin(X/2)
 \left[\operatorname{Re}s\,\sinh Y\sin P
       -\operatorname{Im}s\,\cosh Y\cos P\right].
$$
The [independent oscillator test](test_motion.py) orders the actual displacement matrices, sums over all final occupations of an 18-level oscillator, and checks both quadratures. The production formula uses the full oscillator space.

### Local source write and an unknown age

On a different preparation create $R$ coherently by the actual swap from $L$, then wait $m$ free field comparisons before adding the probe. Its initial $R$ displacement is now $r=e^{-im\theta}U$. Let $A=\langle r|U\rangle$ and $B=w\cdot(\bar r-U)$. For $s=1$ the source work difference is $\operatorname{Re} A$. The same matrix-element calculation gives the signed early-versus-late overlap derivative
$$
 -F e^{-i(P+W)}\sin(X/2)
 \left[A e^B-\bar A e^{-\bar B}\right].
$$
Multiply its negative imaginary part by $\eta d_v/(4Z)$ and sum. At $m=0$ the work difference is **one** and the coefficient is **zero** everywhere. The local swap maps each branch onto the other exactly. At $m=1,8,32$ the work differences are 0.97543, 0.93661 and 0.93705. At face 9, $C_{12}$ is respectively $1.17\,10^{-9}$, $6.39\,10^{-9}$ and $-2.17\,10^{-9}$. The same preparation rule matters even for similarly weighted sources.

## Two different tests of a steady pull

**Average the field wait.** For the two vacuum branches use product identities on $\sin P\sin(X/2)$ and $\cos P\sin(X/2)$. The two phases $P\pm X/2$ have linear parts
$$
 n\,\frac{v^\top P_L v+2v^\top\ell_{R,L}}{108}.
$$
These are precisely the longitudinal phase differences of the probe exit in the presence of each source word. Every remaining factor is a continuous periodic function of the finitely many mode angles $n\theta_j$. The integer certificate below excludes zero for each linear frequency. Each frequency is rational because the grounded Laplacian has integer entries. Each $e^{i\theta_j}$ is algebraic from the rational c2 matrix. By [the transcendence argument](../../band_drift/LIMIT.md#why-detuning-blocks-a-weak-hop), multiplying any mode character by the exponential of a nonzero rational phase cannot give 1. Geometric summation first on trigonometric polynomials and then uniform approximation gives
$$
 \lim_{N\to\infty}\frac1N\sum_{n=0}^{N-1} C_n=0.
$$
This also holds at any fixed local-write age $m$. A short positive run of samples is consistent with this exact result.

**Interleave many weak exchanges.** At fixed total exposure $\tau$, alternate $\tau/N$ of material exchange and one field step. The [finite-chart averaging theorem](../../band_drift/LIMIT.md#one-field-step-between-exchanges) keeps only equal field phases as $N\to\infty$. A nonzero longitudinal difference excludes that equality even at unequal photon numbers. For each of the 18 probe centres and seven launch words retain the entire set of ten source charge arrangements, including moving the hole by an exchange with owner 0. Allow arbitrary permutations of colours within the charge sectors. The certificate checks all 19,980 charge-changing directed moves from this set, excluding source transitions within the ten arrangements. Every move changing probe charge configuration has absolute difference in squared longitudinal norm above 0.143. Every source departure has difference above 0.100. Thus each fixed probe occupancy spans an invariant subspace with the allowed source arrangements and arbitrary radiation. Equal-charge moves cannot move an occupied site into a vacancy in this preparation. The initial probe positions are frozen in this limit even when the source can evolve internally.

### A second independently resonant body

Put the same ten charge arrangements around any of the other eleven pentagonal faces. Each has four stocks, one vacancy and the lower two places from the vacancy in either direction. In isolation the two allowed internal neighbours are degenerate by the pentagon symmetries. **With both bodies present, all 17,600 directed charge-changing moves from the 1,100 pairs have nonzero longitudinal difference.** The same projection argument freezes both occupancy patterns at leading order. It does not address a longer scaling on which simultaneous two-body moves could contribute.

Of these moves, 4,400 are resonant in isolation. The table gives outward-rounded intervals for the absolute change of squared longitudinal norm, in millionths. Divide by 108 to obtain radians per field comparison.

| Face contact distance | Moves | Minimum | Median | Maximum |
|---:|---:|---:|---:|---:|
| 16 | 2,000 | 124.8–124.9 | 1,002.4–1,002.6 | 4,149.5–4,149.8 |
| 32 | 2,000 | 60.9–61.1 | 367.7–367.9 | 1,570.2–1,570.4 |
| 48 | 400 | 51.5–51.6 | 266.0–266.2 | 1,128.1–1,128.3 |

For each summary the exponent inferred from 16 to 32 exceeds that from 32 to 48, including the certified errors. These numbers describe detuning at three graph separations. They do not calibrate a force or a proper range. Indeed, for any fixed internal transition, the **signed** interaction shift is linear in the other body's charges. Averaging its ten arrangements gives exactly zero charge at every site and hence zero signed shift.

### Could a simultaneous transition evade the one-hop test?

Allow arbitrary transitions between the 100 two-body configurations on each pair of rims, including simultaneous changes of both bodies. At readout, pool the terminal four occupied addresses on each rim. Report the histogram of the 16 shortest owner-contact distances across the two bodies. The graph ruler can distinguish nine such histograms at each non-antipodal placement and three at the antipode. The [all-endpoint check](certificate.py) finds that every pair of words giving different histograms has a squared longitudinal norm difference above $2.54\,10^{-5}$, $3.64\,10^{-6}$ and $5.15\,10^{-5}$ respectively for face distances 16, 32 and 48.

Thus **any process that preserves the exact field phase and has both endpoints in these shells preserves the entire separation histogram**, even when arbitrary photon occupations and all orders of hops are allowed. This conclusion uses the same exclusion of a rational phase difference by the mode characters. It does not require a one-hop approximation to such a process. It does require exact phase preservation and shell endpoints. Motion off the rims, a changing geometry, finite detuning widths and a physical range calibration remain outside that implication.

For this check the right side of the grounded solve is the full charge distribution. The denominator is $2^{46}$. Each of the six positive units is within two bonds of a balancing negative unit on its rim. Thus the oscillation of the exact potential is at most twelve by superposition. The error of the squared longitudinal norm is bounded by twelve times the integer residual one-norm divided by the denominator. Subtract the error from **both** endpoints before taking the minimum.

### The certificate

For an oriented edge dipole $e$, write $L$ here for the owner Laplacian, $p=L^+e$, $\rho$ for the full initial charges and $d$ for the exchange's signed charge change. The squared-norm difference is $d^2 e^\top p+2d\rho^\top p$. The [integer checker](certificate.py) uses a grounded approximation $z/2^{49}$ and computes the complete residual $r=2^{49}e-Lz$. By reciprocity any potential difference has error bounded by the oscillation of the corresponding unit-dipole solution times $\|r\|_1/2^{49}$. The maximum principle bounds this oscillation by effective resistance, at most the length of a connecting path. Use one for the first term and twice the eccentricity of owner 0 for each of six charge pairs in the second. The integer residual calculation checks its size before scaling. Order statistics of the lower and upper endpoints enclose the exact order statistics.

## Replay from RER

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.motion
python -B -m "$pkg.release" --verify
python -B -m "$pkg.certificate"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/motion
~~~

Dynamic predictions use double precision and are compared at seven significant digits. The integer bounds concern static energy separations. The moving-probe test leaves OW-26 open on a universal stationary response, physical calibration and strength.
