# How much memory does a thermal record require?

**What if the observation window shrinks?** For n dates [the minimum dimension](CROSSOVER.md) goes from about half of n to n plus one as the ratio of inverse temperature to duration increases through a specific window. [The exact limit](CRITICAL.md) and [its dependence on precision](RESOLUTION.md) describe that window. Run `python3 -IBS crossover.py` and `python3 -IBS critical.py`.

**One purchase or 26?** [The same 156 receipts](PACING.md) test whether elapsed times transfer to repeated purchases. The larger control links 204 changes at 8 to the duration at 19. Run `python3 -IBS pacing.py`.

**What can a third observer test?** The [same payment past through receipt 93](PAST_93.md) allows a clock test at 8. Square-root pricing of two exposures requires a ratio above 9.70 in a stationary comparison. Run `python3 -IBS past_93.py`.

**One local release test.** [Observer 19's earlier comparison](RELEASE_19.md) needs no pilot and handles a varying generator by measuring the drive on matched copies. The quantum bound is sharp. The spherical geometry and source assumptions remain to test. Run `python3 -IBS release_19.py`.

**One unit, three reports.** [At 8, 3 and 10](ONE_UNIT.md) the timing of a single deposit reverses the next answer while all of 40's signed entries agree. A common final test gives a conditional prediction for two releases at 19. The replay below checks the three reports.

**From 10 to 40 and 19.** [Four intervals on a second clock](SOURCE_WINDOWS.md) test a small thermal description on the paired payment books. A work comparison removes the dimension assumption. Run `python3 -IBS source_windows.py`.

**Several probes or a later retest?** [A joint criterion](JOINT.md) gives an exact fit on equally spaced dates and sharp worst cases for one probe or independent blocks. [Sharing whole turns](JOINT.md#sharing-the-constant-part-across-probes) reduces the upper bound even with cross correlations. [Repeat measurements at 10](REPEAT.md) distinguish two descriptions that fit every score pair. Run `python3 -IBS joint.py` and `python3 -IBS repeat.py` here.

**2a · [Physics Commons PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) · finite partial results.** An observer measures the two quadratures of one stationary autocorrelation on a finite set of dates. A proposed closed thermal description has a time-independent Hamiltonian H in dimension d, a Gibbs preparation $\rho=e^{-\beta H}/Z$ at fixed $0<\beta<\infty$ and one Hermitian observable A. Subtract the mean and divide by the standard deviation. Then

$$
 \operatorname{Tr}(\rho A)=0,\qquad \operatorname{Tr}(\rho A^2)=1,\qquad
 C(t)=\operatorname{Tr}\big(\rho e^{iHt/\hbar}Ae^{-iHt/\hbar}A\big).
$$

Use the **unsymmetrized** correlation. A real target requires the imaginary quadrature to vanish within tolerance. Measuring just the real part leaves a different problem.

[Qingyun Qian's accepted contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/19243) gives a finite count of signed gaps and an approximation on a whole time interval. We build on the [spectral probability argument and thermal reversal in that proof](https://github.com/QingyunQian/OpenProblemHunter/blob/a1e35215ff4747981c061320cff29986b689e107/problems/gravitation/PC-008733-thermal-window-dimension/submission/solution.md). Here detailed balance also limits the number of independent readings. The upper constructions fit the specified samples, leaving interpolation free.

| Question | Result |
|---|---|
| How hard is the hardest real correlation on n equally spaced dates? | [Exactly $\lfloor n/2\rfloor+2$ dimensions](REAL.md) for $n\ge3$, allowing every real positive semidefinite Toeplitz target with unit diagonal. There are hard positive definite examples. |
| What if all different dates have zero correlation? | [The minimum is asymptotic to $\sqrt{2n}$](VISIBILITY.md) when the dates can be chosen within a fixed interval T. At 177 dates it is exactly 20. |
| What if a signal range is also certified? | [For any fixed positive variance fraction below one](VISIBILITY.md#a-lower-bound-with-visibility) the same zero test costs asymptotically $(2\pi\beta\hbar/T)n/\log n$. At $2\pi\beta\hbar/T=900$ and fraction at least one half, 177 dates require exactly 178. |
| Which comparison can an observer on the repair law actually make? | [At 10](PAYMENTS.md), one reading in 20 commands agrees with a seven-level scalar thermal model. A genuine binary projector reproducing its mean and correlations needs 20 levels. On 10's own issue count the corresponding minima are 10 and 39. |

## Which clock did the observers measure?

* [Single release and repeated funding](BURSTS.md) separate two predictions from 23 to 8 on their own receipts. [The minimum number of interventions](ANYTIME.md) still leaves exactly 11k−1 independent grant bits on 39k issues at 10 on preparation 0.
* [One sharp hit](HEAT.md) gives a sharp energy cost for a projective measurement and an off-grid prediction at the minimum. [Independent entropy or purity](ENTROPY.md) can raise the necessary dimension. Both tests need the stated thermal calibration.
* [Two donors at 19](GRANTS.md) give a count variance different from that of independent starts. [An unobserved grant program](ANYTIME.md#a-control-for-inferring-a-variance) can also supply a linear variance while holding all eight ordered contact words fixed.

## A positive-frequency test on arbitrary dates

Let $K_{jk}=C(t_j-t_k)$ at n dates. In an energy basis the probability mass at angular frequency $\omega$ sums $\rho_i|A_{il}|^2$ over $E_l-E_i=\hbar\omega$. Write $v_\omega=(e^{-i\omega t_j})_j$. Then $K=\sum_\omega p_\omega v_\omega v_\omega^*$ and $p_{-\omega}=e^{-\beta\hbar\omega}p_\omega$ for $\omega>0$. Form the auxiliary matrix

$$
 S=\sum_{\omega>0}(p_\omega-p_{-\omega})v_\omega v_\omega^*.
$$

All active coefficients are strictly positive. Also $\operatorname{Im} S=\operatorname{Im}K$ entrywise. If K is real, the range of S is closed under conjugation. It contains every active positive-frequency vector and hence every negative-frequency vector too. Thus

$$
 \boxed{\displaystyle \binom d2\ \ge\ \#\{\text{active positive frequencies}\}\ \ge\
 \operatorname{rank}[\mathbf1\ \ K]-1.}
$$

The brackets concatenate columns. When the constant vector lies outside the range, this requires as many positive gaps as the rank. Degenerate energies and coincident sampled phases do not weaken the test. At $\beta=0$ the difference weights vanish. A [six-level example](PAYMENTS.md#sharp-scalar-comparisons) shows why the temperature condition matters.

For a proposed horizon capacity $d_0$ this rules out the specified equilibrium comparison whenever the right side exceeds $d_0(d_0-1)/2$. One must independently establish the capacity, dynamics, observable and error bounds. No entropy-area identification follows from a finite record. The [passive clock](../phase_marks/MANY.md) is another experiment. Its distinct answers test state distinguishability, whereas this experiment asks for inner products of time-translated observables.

## A test with nonzero errors and no lower cutoff on energy gaps

Let $R=\operatorname{Re}K$, $D=i\operatorname{Im}K$, $e=\mathbf1/\sqrt n$, and choose any real subspace $V\subset e^\perp$, extended over the complex numbers. Let $\lambda$ be a lower bound on the Rayleigh quotient of R there. With $T=\max t_j-\min t_j>0$ and $0<\theta<\pi/2$, a sufficient test for $\binom d2\ge\dim V$ is

$$
 \|D\| < \tanh(\beta\hbar\theta/T)
  \left(\lambda-\tan^2\!\theta\ e^*R e\right).
$$

Indeed the phases of a mode with $|\omega|T\le2\theta$ lie on an arc of length at most $2\theta$. Thus $|e^*v_\omega|^2\ge n\cos^2\theta$. For every unit vector $c\perp e$, $|c^*v_\omega|^2\le n-|e^*v_\omega|^2\le\tan^2\theta |e^*v_\omega|^2$. This bounds the contribution of all low modes to $c^*Rc$, applying the same estimate to conjugate vectors. For the high modes the ratio of difference to sum of the two masses is at least $\tanh(\beta\hbar\theta/T)$. Thus $\operatorname{Re}S$ on V dominates the right side. Adding D preserves strict positivity there. The rank claim follows by projection. All norms here are operator norms.

For the single-hit records at $n=20,39$ take $V=e^\perp$. The target is $n(I-ee^*)/(n-1)$. An error at most 0.001 in complex modulus per off-diagonal entry, with unit diagonal, changes each of the real and imaginary matrices by norm at most $(n-1)/1000$. At $\beta\hbar/T\ge1$ use $\theta=\pi/6$ and $\tanh(\pi/6)>1/3$. [Exact inequalities](sharp.py) retain both positive-temperature scalar lower bounds. These estimates concern the scalar fits. Exact binary rank divisibility and exact clock rescaling have separate hypotheses.

## Replay

From this directory use Python 3.11 or later with assertions enabled.

~~~sh
python3 -IBS real.py
python3 -IBS visibility.py
python3 -IBS books.py
python3 -IBS sharp.py
python3 -IBS bursts.py
python3 -IBS anytime.py
python3 -IBS heat.py
python3 -IBS entropy.py
python3 -IBS grants.py
~~~

Use **python3 -IB gather.py** in the reference environment for the [single releases and funding controls](gather.py). [Two-donor acquisition](GRANTS.md#reproduce) has its own replay.

The [native acquisition](acquire.py) runs with the reference environment using `python3 -IB acquire.py`. It checks both original preparations, both priority orders and both loop orders against the archive. The [reading protocol](PAYMENTS.md) distinguishes externally scheduled commands from readings on the local issue clock. These comparisons do not assume a thermal origin of either sequence or a physical temperature for the repair law.
