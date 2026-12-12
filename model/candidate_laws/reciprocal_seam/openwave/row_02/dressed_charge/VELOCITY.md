# Can the speed of the charge test a mass without assigning a momentum?

**A stronger push raises the measured energy and slows the negative charge.** At unit exchange gain the rise exceeds **0.36122** exchange units and the speed falls by more than **0.32842** guide pitches per exchange exposure, with simultaneous 99% counting coverage on the simulated comparison. This rules out identifying those two guide readings with kinetic energy and speed on one positive relativistic mass shell. Changing the proposed momentum calibration cannot remove the discrepancy.

[Reproduce the comparison](shell_velocity.py) · [Independent calculation and controls](test_shell_velocity.py) · [Original experiment](RECOIL_CLOCK.md) · [Level 202 delivery](../catalogue_balance/README.md)

## A test that uses just two comparisons

Suppose the measured kinetic increment $K$ and the magnitude of the velocity $v$ refer to the same freely moving body in a single inertial frame. The rest energy is $R>0$ and the common signal speed is $c>0$. On a future timelike branch with $E=R+K$, $E^2=R^2+c^2p^2$ and $v=c^2|p|/E$, eliminating $p$ gives the following relation.

$$v^2=c^2\left(1-\frac{R^2}{(R+K)^2}\right).$$

The right hand side increases strictly with $K$. [Lean `balance` and `speed_order`](Velocity.lean) prove the elimination and the required nondecreasing speed order, including the massless limit. One positive pair of readings is insufficient because a choice of $R$ fixes a compatible $c$. Two readings in reverse order reject every common choice. This tests the velocity hypothesis as well as the [kinematic mass shell](../../../../../../Lean/Geometry/MassShellKinematics.lean). An observer measuring only a longitudinal component of a motion with variable transverse velocity could see a reversal. The test takes the charge current per incident density on this one-dimensional branch as the full velocity and uses the phase relative to the resting ray as its full kinetic increment.

## What did the two receivers record?

Reuse the [electrode impulse](impulse.py) at the 2661–2663 strict birth on a **Level 4 replica** of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archived journal authenticates the opening and enrollment. The voltage schedule, guide, launch, coherent reference and simultaneous exchange dwell are supplied. This is a retrospective test of the [same seeded counts](recoil_clock.py). There is no transfer of the result to the Level 202 candidate by address or charge alone.

At each strength the same lower weak charge is released onto 66 positions. Observer **5017** and its neighbour **5019** read the two quadratures of the projected moving return against the zero-push return on separate copies after nine comparisons. In the continuing record programme $h=1/3$ gives three exchange exposures. On other copies the right bank beginning at 5019 counts the charge at launch and after twelve comparisons. Each binary setting uses $N=2^{34}$ accepted inputs. The pulse and the reference isolate the positive branch, with phase differences on the principal interval. The number of holds sets the applied pulse. It does not measure the flight time.

| Holds | Positive X | Positive Y | In right bank at launch | In right bank after | $K$ | $v$ |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 10,732,689,116 | 271,498,661 | 8,567,445,456 | 9,477,718,583 | 0.439562 | 0.874250 |
| 18 | 2,241,294,095 | 2,803,584,010 | 8,577,084,955 | 9,138,940,057 | 0.800833 | 0.539620 |

Divide the negative angle of $(2X-N)+i(2Y-N)$ by three to recover $K$. The velocity estimate is $66(\text{after}-\text{before})/(4N)$. The same comparison at half gain gives a rise above 0.17943 and a fall above 0.15741. A control using the two measured increments and synthetic speeds from a common shell with $R=1/24$ and $c=1$ gives increasing speeds. The test does not reject that control.

**Resolution.** The [66-position boundary estimate](MOVING_CLOCK.md#finite-aperture-and-counts) gives a rescaled amplitude error $b\le 4\sqrt{2}\,4^{28}/(28!(1-4/29))<1.6\times10^{-12}$ through four exposures. At the central two entries the vector error is at most $\sqrt{2}b$. Normalizing against a unit vector at most doubles it. Projection probabilities differ by at most twice that normalized error. The speed is the time average of the cut current times 66, a two-entry quadratic form of norm at most one on the rescaled amplitudes. Its error is at most $2\sqrt{2}b+2b^2$ before launch error. Both estimates fit within $10^{-10}$. The same allowance covers the projected complex return against the reference.

A union bound across all 48 settings at $d=0.00002$ gives $96\exp(-2Nd^2)<0.000104$ under the simulated binomial model, also by conditioning on each preceding calibration. At seed 2669335 the simulation records 16,492,654,014,367 rejected trials. With the two-entry rotation signal above 0.012, [the launch and phase estimates](RECOIL_CLOCK.md#counting-and-end-effects) bound the angular error by $a=\tfrac12\arcsin(\sqrt2(d+10^{-10})/0.012)<0.00118$. Using the orthogonal ray weight $\sin^2 a$ and visibility above 0.999 gives

$$
|\delta K|\le (\arcsin(2a^2+10^{-10})+\arcsin(2\sqrt2 d/0.999))/3<0.000022,
\qquad |\delta v|\le 2a+33d+10^{-10}<0.0031.
$$

Subtract both endpoint errors from each difference. These bounds include sampling, ray selection and the end effects on the ideal guide. They do not estimate systematic uncertainty in a physical clock or the identification of a guide velocity with free motion.

## What does the slow response identify?

In the interior the alternating electric reading gives $M=1/24$. Let $J>0$ be the exchange gain. The [two-component calculation](MOVING_CLOCK.md#two-signals-on-the-same-path) gives $K=\sqrt{M^2+J^2\sin^2 q}-M$ and $v=J^2\sin q\cos q/(K+M)$ for pulse phase $q$. The neutral timing signal has speed $\cos q$. Dividing $v$ by that changing speed explains the apparent agreement at unit gain with $R=1/24$. A common ruler and clock allow one fixed speed conversion.

Put $x=K(2M+K)=J^2\sin^2 q$. The squared guide velocity is
$$
F(K)=\frac{x(J^2-x)}{(K+M)^2}
=J^2+2M^2-(K+M)^2-\frac{M^2(J^2+M^2)}{(K+M)^2}.
$$

The interior continuation to small phase gives
$$
F(K)=\frac{2J^2}{M}K-\left(4+\frac{3J^2}{M^2}\right)K^2
+\left(\frac4M+\frac{4J^2}{M^3}\right)K^3+O(K^4).
$$
Thus $2K/v^2$ tends to the **guide inertia** $M/J^2$. This fixes only $R/c^2$ in a putative leading-order Lorentz description. Taking $c=J$ gives $R=M$ and a mismatch of $-4$ in the coefficient of $K^2$. Allowing both parameters to vary, the only fit through second order is
$$R=\frac{3J^2 M}{3J^2+4M^2},\qquad c^2=J^2R/M.$$
The third coefficient of guide minus shell then equals $-20/(3M)-64M/(9J^2)$. At unit gain the fit is $R=18/433$, $c^2=432/433$ and the mismatch is $-4328/27$.

**Any three distinct positive increments.** For the exact interior functions write $h(K)=F(K)-c^2[1-R^2/(K+R)^2]$ and $H(K)=(K+M)^3 h'(K)/2$. Direct differentiation gives
$$
\frac{H'(K)}{(K+M)^2}=-4(K+M)-\frac{3c^2R^2(R-M)}{(K+R)^4}.
$$
For $R\ge M$ this is negative. For $R<M$ it decreases strictly. Thus $H'$ has at most one positive zero. Since $h(0)=0$, three further positive zeros would force at least three positive zeros of $h'$ and hence of $H$, then two of $H'$ by Rolle's theorem. This is impossible. These statements concern the exact interior formula. The discrete settings do not resolve an arbitrarily small deviation near zero. A low-energy approximation on a qualified domain could nevertheless be useful.

The guide readings resolve the dependence of speed on energy. To apply the [rest-energy inference](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) to a Level 202 electron candidate, identify a common physical branch with calibrated velocity and kinetic energy, or acquire an independent energy reference on the localized excitation. This test gives no bound on its rest energy.

From the RER root, the first command optionally accepts `--archive` followed by the electric release's observations directory for a manifest check.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.shell_velocity
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/{test_recoil_clock,test_shell_velocity}.py
~~~
