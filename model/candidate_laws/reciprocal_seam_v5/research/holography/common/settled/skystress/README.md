# Can the measured pulse supply the sky's normal source?

**2a · Local comparison.** The sharp BD activation has slope $k=\pi/4$ radians per transfer. A filtered comparison on the same six homes enacts a regional modular phase and distinguishes its sign at A. The unfiltered BD pulse fails the regional thermal test. Equal visit counts alone cannot fix the modular advance.

**2b · Conditional result.** Two calibrations suffice on the reference slice. The central duration per action $k$ must be $\tau/a=\pi^2/(2\ln2)$. The independently measured **increment** of Killing energy must be uniform per equal Cartesian cell of the three detector means, in spherical average. Together they give
$$
 a^4\partial_p T_{nn}=\frac{3\ln2}{8\pi^2}=0.02633643479\ldots
$$
under angular homogeneity. The radial cell rule is necessary as well as sufficient for the full concentric prediction in this model. A supplied equal-cell survey verifies the calculation. The primary does not by itself assign the cells this physical exposure.

[Plan](PLAN.md) · [Experiment](normal.py) · [Receipt](readings.json) · [Tests](test_normal.py) · [Two turns and a pressure test for all ten contractions](PRESSURE.md)

## The clock comparison

Use v5 job 20261216-v5-r13952-02, Level 202 shot 0. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [six-home reader](../sky/sky.py) checks 782,777,730,731,728,776 plus 1600534000, in D,B,A,C,H,J order. The external H–J field adds a common phase. All later trials are controlled continuations.

Write $p=\Pr(BD)$ and $q=1-p$. At the fair primary, BD records blank, B or D with probabilities $(1/2,1/4,1/4)$. Let $N$ project onto the two occupied alternatives and $X$ exchange them. The [calibrated pulse](../ledger/README.md) is $k(N-X)$. In these diagonal mixtures its mean is $kp$. The occupation cost $kN$ and the pulse agree on this mean. They differ on coherent alternatives. In particular the recorded modular generator up to a constant is $(\ln2)N$. The bare pulse has a zero mode even within the occupied pair, so no temperature makes its Gibbs weights these three probabilities.

**An actual modular operation.** On a fresh four-site alternative route each site in turn to C by two-pulse swaps. Apply one C–H comparison, or three if the site is in a specified set $S$. Require H vacant after that sequence and undo the routing. A surviving stock contributes $(1-i)/2$ at its unique tested site, or $(1+i)/2$ for a selected site. Thus the bank $F_S$ succeeds with probability $1/2$ independently of input and gives phase $i$ to the selected alternatives relative to the others. Keep all failures.

Twice using $F_D$ effects the reflection $Z_D$. With $U$ a BD pulse, the accepted sequence $U Z_D U Z_D$ gives $\exp(-2ikN)$ up to a global phase. The matched control $U Z_B U Z_D$ reverses the sign. Each succeeds on $1/16$ of inputs. Each uses exactly 18,50,80,72,24,0 visits on D,B,A,C,H,J for the sequence. Split a B-terminal copy once across BA before it and use $F_{\{B,D\}}$ followed by BA as analyzer. A scores a hit with probability $1/32$ versus zero per B-terminal launch. Without the filters, two BD visits simply swap. Indeed all unmarked neutral pulse words preserve the sum of amplitudes up to one common phase. Such a word returning both helpers empty on the whole input cannot apply a nonconstant diagonal phase there.

**Which clock can see this?** In the blank-versus-occupied regional algebra $\mathbb C\oplus M_2$, $N$ is central. The reference modular flow on those observables is trivial. The B–A interference measurement uses a larger joint algebra and a prepared path across the two sectors. It verifies a relative phase representing the regional modular generator on the extension. It does not show that the regional statistics alone time this phase, or that the larger algebra has the same modular generator.

**Calibration still required.** The measured gap on the sharp register is $\ln(2)$ from the reference occupancy ratio, independently of the area response. The phase comparison implements a modular step of magnitude $2k/\ln2$ on the principal branch. Assume the usual static de Sitter modular normalization $\beta_0=2\pi a$ at the centre and that pulse **availability** $kN/\tau$ supplies the reference thermal energy. The ratio of occupied to vacant probabilities gives
$$
 \exp[-2\pi a k/\tau]=1/2,\qquad \tau/a=7.1194146625 .
$$
The bare exchange at this temperature would predict probabilities $(4/9,4/9,1/9)$ on blank and the two exchange modes. The filtered step is an independent calibration protocol. Its gate overhead and success probability cannot be silently counted as two physical pulse durations. A reference-subtracted central energy increment of $k\,dp/\tau$ requires an independent proper-time or energy comparison. If the compound phase itself advances central time by $2\tau$, a radial echo lasting that long must turn at $r=\tanh(\tau/a)=0.99999869026$. This follows from the optical ruler $y=\operatorname{atanh}r$. The calculation has no observed echo at that setting.

## The radial test without an entropy fit

Let $\mathbf r=(X,Y,Z)$ denote the **exterior detector means**, with $r=\sin\chi=|\mathbf r|$ on the proposed round hemisphere. Make the statistical ruler and static lapse physical hypotheses. The Killing volume is especially simple,
$$
 \cos\chi\,dV=a^3\cos\chi\sin^2\chi\,d\chi\,d\Omega
              =a^3 d^3\mathbf r .
$$
Thus a uniform allocation in the three linear detector coordinates gives $\partial_p T_{nn}=3k/(4\pi a^3\tau)$, as claimed. No area slope determines $k$ or the reference occupation ratio. Integrating against $2\pi W$ on a cut $R=\sin\chi_R$ gives $(\ln2)\Phi(R)$. In fact the dimensionless response from a normalized radial allocation $d\mu$ is
$$
 F(R)=\int_0^R\frac{1-\sqrt{1-R^2}/\sqrt{1-r^2}}{R}\,d\mu(r).
$$
For $d\mu=3r^2dr$ this equals $\Phi(R)=R^2-\tfrac32\cot\chi_R(\chi_R-R\sqrt{1-R^2})$. Conversely, writing $z(R)=\sqrt{1-R^2}$, differentiation gives
$$
 \frac{z(R)}{R}(RF)'=\int_0^R\frac{d\mu(r)}{\sqrt{1-r^2}}.
$$
For $\Phi$ a second differentiation recovers $3R^2\,dR$ after multiplying by $z(R)$. This determines the interior shell averages. Concentric data alone leave angular redistribution and possible horizon terms unresolved.

**Survey control.** Label trials independently by $u$ uniform on $(0,1)$. Use $r=u^{1/3}$ for equal Cartesian cells. The control uses $r=u$. Measure BD flips on matched copies at $p=1/4,3/4$. The probability $p/2$ follows from the isolated neutral transfer. With common random thresholds, four times the difference of the binary scores has mean one and lies in $[0,4]$. Multiply by the above kernel. For $2^{20}$ simulated trials the predictions at $R=.4,.6,.8,.95$ pass simultaneously within .01125. The alternative control misses every prediction. This bound follows from Hoeffding and a union over eight rates with failure probability $10^{-6}$. The labels are supplied quadrature points. They do not turn the measured arm action into a local bulk stress without the coverage hypothesis.

## A check on absolute energy and pressure

The preceding first variation holds the reference volume and clock fixed in the pairing. As a different hypothesis put the entire baseline $kp/\tau(p)$ in the changing Killing volume $4\pi a(p)^3/3$, with $a=L\sqrt{1-p}$. At $p=1/2$, $a'/a=-1$. The absolute density slope divided by the desired one is
$$
 \frac{5-\partial_p\ln\tau}{2}.
$$
A fixed duration gives **2.5**. Applying the modular calibration afresh at each weight gives $\tau=2\pi ak/\ln(2q/p)$ near the reference and a slope factor **0.11461**. The absolute prescription would instead require $\partial_p\ln\tau=3$. Even the exact reference equality $8\pi G\rho_0=3/a^2$ when $G\ln2=\pi L^2$ fails to resolve this difference. The reference-subtracted variation and an absolute changing energy inventory are physically distinct.

One normal measurement leaves the pressure undetermined. If the same increment were proved for every unit timelike direction, the tensor in an orthonormal frame of signature $(-+++)$ would be $-\rho' g$. For an isotropic perturbation with pressure slope $w\rho'$, a frame of speed $3/5$ instead sees the factors 1, 1.5625 and 1.75 for vacuum, dust and radiation. Those are discriminating targets. A modular step on one fork does not supply that additional frame comparison.

From RER run

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress.normal
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skystress
```
