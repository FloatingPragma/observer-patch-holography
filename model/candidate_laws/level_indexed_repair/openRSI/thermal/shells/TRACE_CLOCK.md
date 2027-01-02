# Four simultaneous readings recover a clock phase through arbitrary mixing

**2a and 2b · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · OW-26 and OW-27.** Ada and Bo compare the durations of two paths using spatial detections. A field gradient can imitate a clock shift. A second transition helps if the shifts cancel in a known combination. Here the two excited levels can even mix, differently on the two paths, with noncommuting perturbations and shot-to-shot changes.

In this three-level experiment **four simultaneous, separately prepared probes suffice and three cannot guarantee the answer** under the single-use binary measurement rules below. An alternative uses an entangled pair on one split path. Both measure a phase of the relative evolution. Its interpretation as a gravitational delay needs a separate condition on the trace of the disturbance. We give an exact counterexample without it.

[Replay and controls](trace_clock.py) · [Two diagonal shifts](DETUNING.md) · [Fringe predicted from two launches](FRINGE.md) · [Clock calibration](../../clock/VISIBILITY.md)

## What the phase measures

On each arm h use one isolated level 0 and a doublet. In angular frequency units on local proper time write the generator as $e_h\oplus H_h$ with a scalar and a Hermitian two by two block. Take the adjoint of the evolution on arm 1 times that on arm 2. Factor out the relative phase of level 0 to write the result as $1\oplus M$. Then

$$
 z=\det M
 =\exp\left(i\int_1(\operatorname{tr}H_1-2e_1)\,d\tau
             -i\int_2(\operatorname{tr}H_2-2e_2)\,d\tau\right).
$$

Indeed the logarithmic derivative of the determinant of a propagator is the trace of its logarithmic derivative, here $-i\operatorname{tr}H_h$. This requires no commutation assumption. The phase is insensitive to every traceless part of each block, however large. Take $\operatorname{tr}H_h-2e_h=\Omega$ with a common calibrated nonzero constant and control launch and reunion contributions. Then $z=\exp(i\Omega(\tau_1-\tau_2))$. Only this angle modulo a full turn is measured.

**A direct interference experiment.** Put two distinguishable co-moving probes on the same split path. On each arm require identical evolution on both, without interaction. Prepare a balanced coherent superposition of $|00\rangle$ and $(|12\rangle-|21\rangle)/\sqrt2$. On the second vector the relative evolution acts by the determinant, by expanding the two products. With the clock unread, the internal overlap after removal of a common phase is $(1+z)/2$. Hence, for stable z and a matched nonzero reference, the predicted squared visibility ratio is

$$
 W=(1+\operatorname{Re}z)/2.
$$

Measure that ratio separately, controlling external overlap and losses as in the [fixed fringe model](../../clock/VISIBILITY.md#records-and-test). It tests the phase prediction below. If phase averaging erases the reference, this ratio is undefined. The product experiment can still work.

## Four split paths and only binary detections

Use a separate copy of the experiment with **four** simultaneous probes. Split and read each separately, with no entangled preparation. In a given shot let the complex fringe for a pure input u in the doublet be $F_u=c\langle u|M|u\rangle$, and for level 0 let $F_0=c$. The complex overlap c, of modulus at most one, includes the arbitrary common spatial phase and scalar clock phase. It may vary jointly with M. Require the same c and M across the probes, conditional independence of detections given these shot variables and the chosen settings, and choices of settings independent of them. Randomize settings between shots under the same distribution. Include all trials and calibrate detector imbalance. These assumptions can fail with correlated readout noise or unequal losses.

On each probe choose $\chi$ uniformly from $0,\pi/2,\pi,3\pi/2$ independently. Record its binary spatial output $D=\pm1$ with conditional mean $\operatorname{Re}(e^{i\chi}F_u)$. Form $X=2e^{-i\chi}D$. Averaging over the four settings gives F. Use the first two probes on doublet inputs u,v and the last two on level 0. Measure

$$
 C_{uv}=\mathbb E[X_1X_2\overline{X_3X_4}].
$$

Using level 0 on all four gives $D_0=\mathbb E|c|^4$. Require a positive floor. With the ordinary Pauli eigeninputs $x\pm,y\pm,z\pm$ in the doublet form

$$
 N=C_{x+,x-}+C_{y+,y-}-\tfrac12(C_{z+,z+}+C_{z-,z-}).
$$

Then $N=\mathbb E[|c|^4 z]$. In fact for $M=aI+\sum b_j\sigma_j$ the first two conditional terms without the common factor give $a^2-b_x^2$ and $a^2-b_y^2$, and the subtracted average gives $a^2+b_z^2$. The difference is $\det M$. This holds on every shot before taking the statistical average. The four different input pairs need only sample the same distribution of disturbances.

For a fixed z the answer is **$N/D_0=z$**, even when the ordinary single-probe fringe vanishes. For variable z the answer is a fourth-power weighted phase average. A modulus below one can detect scatter. It cannot be interpreted as the overlap of a pure clock on one shot.

**Uncertainty.** If each complex numerator setting has absolute error at most e and the reference has error at most d on a simultaneous confidence event, the numerator error is at most $3e$. Use the real part of the observed reference for $\widehat D_0$. Since $|N|\le D_0$, the error of the measured ratio is at most $(3e+d)/\widehat D_0$ when $\widehat D_0>d$. Include drift and model errors. For independent shots, each real or imaginary component of the raw product lies in $[-16,16]$. A conservative simultaneous statistical error e for all five complex settings follows from at least $1024\log(20/\alpha)/e^2$ shots per setting at failure probability $\alpha$, by Hoeffding's inequality on both components and a union bound. This can be costly for weak contrast.

## Why these resources matter

**Three simultaneous probes can fail.** Let c be an independent uniform fourth-root phase. Compare two laws with $M=\pm I$ or $M=\pm i I$ with an independent fresh fair common sign in each shot. Their determinant phases are respectively $1$ and $-1$. The sign flip within a doublet is itself a special unitary rotation. For any input with doublet population p the conditional fringe is $c(1-p+p\lambda)$ where $\lambda$ is the signed scalar. Products of at most three detections can involve only terms with equal numbers of c and its conjugate after averaging. These have degree zero or two. At degree two the sign removes the cross terms and leaves exactly the same values for both laws. This covers every joint probability of up to three binary path outputs, including different phase settings and arbitrary pure inputs. Repeating with fresh independent disturbances cannot distinguish the laws. Adaptive choices use the same probabilities on each observed branch. Access to a phase monitor, repeated use of the same hidden rotation or joint entangled inputs changes the problem.

**Four numerator settings are also minimal for this linear identity.** Consider expressing the determinant as a sum of constant multiples of $\langle u|M|u\rangle\langle v|M|v\rangle$ on pure doublet inputs. An identity on unitaries extends to all complex matrices. On $aI+i\sum b_j\sigma_j$ with real coefficients it holds first on the unit sphere, then everywhere by homogeneity, then for complex coefficients by polynomial identity. On Hermitian matrices keep just real parts of the multipliers. Both signs are necessary because the determinant is positive on I and zero on every rank-one projector. With three or fewer nonzero terms, some sign occurs once. Evaluate on the projector orthogonal to one input of this lone term. Every opposite term must vanish there by positivity, so each contains that same input ray. A matrix interchanging that ray and its orthogonal ray would then have zero determinant, a contradiction. Also the coefficients must sum to one by evaluating I and their weighted sum of input Bloch dot products must be $-3$ by evaluating the three Pauli matrices. Their absolute sum is at least three. The displayed formula attains both bounds in this class.

## What still imitates gravity

An added scalar $\delta_h I$ on the doublet changes the angular frequency by $2\delta_h$. In particular at equal holds t a differential shift of $\Omega\Delta\tau/(2t)$ exactly imitates a delay $\Delta\tau$. If the unperturbed doublet is scalar the **whole** relative operator can agree, so no number of settings of these kinds excludes this alternative. Independent bounds on the two trace integrals are necessary. A bound $\beta$ on their differential error in radians gives phase error in chord distance at most $\min(2,\beta)$. Leakage between level 0 and the doublet and unequal rotations between probes are separate controls. If each probe independently picks a fair sign on the doublet when $M=\pm I$, the four-probe numerator vanishes although every individual determinant is one.

## A prediction on the repair records

Use the [seven bounded Level 202 preparations](SEVEN.md) at opening 1486, command, route and shift zero, thresholds 113 and 118, for each priority separately. At receipt 28 in the first purchase, observer 3's delivered count of 40 is 129, 132 or 135. The replay checks 144, 147 or 150 receipts at 40 respectively and 198 at 19 per purchase on all 104 repetitions. Call these classes a,b,c. Require the same physical comparisons on copies pooled within one class.

On matched copies put arm 1 at 19 and arm 2 at 40. Let $x_i$ be the stationary proper interval at 19 per interval at 40. Use [two launch turns](FRINGE.md#what-the-launches-determine) to set $s=(x_b-x_c)/(x_a-x_c)$ independently. Suppose the phase law in each exposure is $z_i(t)=\exp(i[d_i+f(t)+\Omega x_i t])$ with setting offsets $d_i$, common hold term f and t on 40. Use the four-probe measurement at five settings and predict the phase on the reserved sixth.

$$
 z_b(T)=z_b(0)\ z_a(sT)\ \overline{z_a(0)}\ \overline{z_c(sT)}\ z_c(T).
$$

Substitution cancels both types of offsets and uses no winding count. With one fixed s and complex errors bounded by e after projection to the closed disk, comparison against a sixth phase has tolerance $6e$ by telescoping. Alternatively predict the reserved **two-probe** W to within $5e/2$ before including its own measurement and transfer error. This latter comparison requires the same logical phase in the two instruments, including offsets. Timing errors need an independent bound on accumulated phase per time. The receipt counts are measured premises. The two launch turns, coherent probes, matching of proper holds and control of the trace remain physical inputs.

The design builds on [combination clocks](https://arxiv.org/abs/1709.01247), [correlation spectroscopy](https://arxiv.org/abs/2007.02193), [quantum determinant estimation](https://arxiv.org/abs/2504.07497) and the [OpenRSI visibility discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15826#issuecomment-8313341758). It gives conditional predictions and no experimental gravitational visibility measurement.

Run **python3 -IBS trace_clock.py** for receipt checks and exact synthetic controls.
