# Can the field and the hand use one local clock?

**1, 2a and 2b · First two Dwell experiments, 18 December 2026.** A corner records whether its last measured rate crossed a threshold. In Action, the fraction reserved by that bit can be estimated from the rates on 80-home spheres. The same estimate predicts the hand signs on 320-home spheres better than any tested constant hand speed. The earlier edge-only Dwell rule leaves a uniform field oscillation unchanged while slowing the hand. That is an observable obstruction to a common clock under the original pin calibration.

These are experimental variants of the [Unison Arc reference](../unison/round_screen/README.md). A controller changing two instruments together remains compatible with the records. The law search continues.

[Plan](PLAN.md) · [Dwell](law.py) · [Action](action.py) · [Reader](read.py) · [All scores and receipts](read.json) · [Independent checks](test_independent.py)

## 1 · What the bit changes

In each trial home 0 and the last home, 79 or 319, verify matching active commitments after [delivery](../unison/observer.py). Each of Dwell, the disabled reference and Action has four Level 1 and four Level 2 settlements on separate allocations. All 24 stops enter. No external pulse is scheduled. Transfers, meter recoil and measurement noise continue. A write means one active source commitment. The hand does not accrue extra phase during final delivery.

For measured corner rate \(r_{i,t}\), start with zero bits and use

\[
 b_{i,t+1}=1\{r_{i,t}^2\ge 4/(2s)\},\qquad
 d_{i,t}=1-\alpha b_{i,t},\qquad h=s=1/3.
\]

The threshold is two standard deviations of the rate meter's additive error. Each home records the three bits in force for that write. The reader checks every copy against the preceding rates. The enabled rules set \(\alpha=1/2\). The disabled control records the bits and uses full exposure.

Let \(A_i,w_e,R\) come from the supplied [round chart](../unison/round_screen/geometry.py). Define \((Gx)_{ij}=\sqrt{w_{ij}}(x_i/\sqrt{A_i}-x_j/\sqrt{A_j})\), \(D=\operatorname{diag}(d)\) and \(m^2=(3/2)/(4R^2)\). The two half kicks use stiffness \(K\). The drift uses \(J\).

| Instrument | Edge coefficient \(e_{ij}\) | \(K\) | \(J\) |
|---|---|---|---|
| Fixed | 1 | \(G^TG+m^2 I\) | \(I\) |
| Dwell | \(d_i d_j\) | \(G^T\operatorname{diag}(e)G+m^2 I\) | \(I\) |
| Action | \((d_i+d_j)/2\) | \(G^T\operatorname{diag}(e)G+m^2 D\) | \(D\) |

Action assigns each corner half the energy of each incident edge and weights its coherent local generator once. In both enabled variants the phase increment at a home is \((\pi/6)\bar d\), with the mean over its three corners. Thus the hand alone cannot distinguish Dwell and Action on identical rate histories.

## 2a · Rate predictions from delivered reports

Condition on the allocation and load path. The difference of two equal-precision opening comparisons determines the odd-load decision. It is independent of their mean error, so the stop and reported transfers can be held fixed under the [split law](../unison/FIELD.md). Let \(f\) be the signed transfers read from the journal. The following Gaussian calculation predicts the rate reports with the position outcomes integrated out.

\[
 p_* = p-hKx/2+G^Tf+\xi_1,\qquad r=p_*+\epsilon,
 \qquad x'=x+hJp_*+\zeta,\qquad p'=p_*-hKx'/2+\xi_2.
\]

The opening covariance is \(3I/2\) on the centered canonical variables. The two independent kick recoils each have covariance \(s(G^TG+m^2 I)/4\), the drift recoil \(sI/2\) and the rate error \(I/(2s)\). The detector strengths per write stay fixed. These variables describe a probability calculation. The reader accesses only the commitments and the stated calibration.

Given preceding reports, let \(e=r-\widehat p_*\) and let \(S\) be its predicted covariance. For \(q\) corners add

\[
 -\tfrac12\left(q\log(2\pi)+\log\det S+e^TS^{-1}e\right)
\]

to the log score. Condition on the reading by the Gaussian mean and covariance update, finish the write and compute the next bits. This is a product of predictive densities. Treating a selected entire bit string as an exogenous conditioning event would change the calculation. The [dense test](test_independent.py) freezes the coefficients along a realized trajectory and evaluates its density at that trajectory.

The opening half of each history ends after \(\lfloor T/2\rfloor\) writes. Filters and hand phases carry through the split. The following are later summed log densities in nats, rounded to integers. Compare entries within one row. Opposite assigns the chart antipode's share while preserving the histogram each write.

| Preparation | Later writes | Corner rates | Fixed | Dwell | Opposite Dwell | Action | Opposite Action |
|---|---:|---:|---:|---:|---:|---:|---:|
| Dwell | 220 | 30,840 | −1,979,022 | **−64,026** | −125,122 | −82,738 | −113,125 |
| Fixed | 215 | 32,070 | **−71,099** | −438,601 | −413,596 | −397,389 | −374,015 |
| Action | 154 | 18,708 | −78,026 | −44,072 | −47,892 | **−40,546** | −47,216 |

The generating rule led on seven of eight Dwell histories and all eight in each other preparation. On the five-write Dwell trial L1-3802, Action led by 1.85 nats in the later half. The mean per-write squared innovation \(e^TS^{-1}e/q\) for each generating rule was respectively 1.004, 1.012 and 0.997. The observations test these specific response laws. A broad change of meter calibration is outside this comparison.

## 2b · Independent hand readings

At each actual load-triggered hand read, sum the predicted increments since the last reset. For angle \(\phi\) the signed mean is \(\cos\phi\) at even homes and \(-\sin\phi\) at odd homes from the [negative phase rotation](../unison/versions.py). Score the squared difference of the predicted positive probability and the indicator of a positive outcome. The separate sign draws never control a later rate. Smaller mean loss is better.

| Preparation | Later signs | Half, local | Half, opposite | Full |
|---|---:|---:|---:|---:|
| Dwell | 3,089 | **0.1295** | 0.1426 | 0.2558 |
| Fixed | 3,396 | 0.2442 | 0.2410 | **0.1253** |
| Action | 2,581 | **0.1262** | 0.1518 | 0.2446 |

**Across levels.** The [transfer test](transfer.py) varies \(\alpha\) from 0 to 0.95 by 0.05. Only the first halves of the four Level 1 Action rate histories, 50 writes, choose the fraction. **0.50** led the next grid value, 0.55, by 17.63 nats. On all **7,558** Level 2 hand signs, the frozen forecast scored **0.12448**, opposite 0.14008 and fixed 0.19390. Even allowing all those signs to select a constant speed from 0 through 1 in steps of 0.05 gave 0.13507 at speed 0.70. The sign grid also preferred 0.50. The [results](transfer.json) test a specified family across levels. These signs overlap the earlier table.

**Home 0 alone.** The [local displacement check](LOCAL.md) retains the common fractions 0.35 through 0.50 on the tested grid for Action. It retains none for edge-only Dwell. The 29 early Action hand signs prefer 0.65. Taking that point estimate literally fails the later directional displacement test. The 14 later signs favour full speed over half, 0.176 versus 0.186. The local test has limited resolution and cancels the kick. It supplies no independent pin calibration.

## Why the pin matters

The normalized vector proportional to \(\sqrt A\) lies in the null space of \(G\). For Dwell the projection of every coherent step onto it is therefore exactly the fixed pin oscillator, even when the bits vary. The projected repair drive vanishes. The model and reference give the same prediction on this channel under the same calibration. The later mean normalized squared error of the fixed pin reader on Dwell was 1.006. The changed hand cannot represent a common time rescaling of that oscillator.

For a spatially uniform constant share \(d\) and edge eigenvalue \(\lambda\), the Dwell squared frequency is \(d^2\lambda+m^2\). For Action it is \(d^2(\lambda+m^2)\). The latter scales the whole coherent generator. The exact split phase per write is \(2\arcsin(h\omega/2)\) in the oscillatory range, so the finite acquisition still has a dispersion correction. The homogeneous formula does not diagonalize a varying exposure pattern.

## Spatially and temporally varying exposure

Consider a smooth, positive prescribed lapse \(d(u,x)\) and a fixed spatial metric \(q\) on the round sphere of radius \(R/\sqrt{3/2}\). For the candidate metric \(-d^2du^2+q\), the coherent Action continuum comparison takes the form

\[
 \partial_u(d^{-1}\partial_u\phi)
 =\operatorname{div}_q(d\nabla_q\phi)-m^2d\phi .
\]

The derivative acts on the inverse lapse too. The scalar curvature of this metric is \(\mathcal R_q-2d^{-1}\Delta_q d\), with \(\Delta_q=\operatorname{div}_q\nabla_q\) and \(\mathcal R_q/8=m^2\). Conformal coupling in 2+1 dimensions requires replacing the potential \(m^2d\) by \(m^2d-\Delta_qd/4\). The [curvature trial](curvature.py) makes this change. Binary variations can make its frozen quadratic form indefinite. The [retained-share experiment](RESERVE.md) tests a local way to bound that form. Smoothness of the observed feedback, convergence to this metric and a unique physical clock remain open.
