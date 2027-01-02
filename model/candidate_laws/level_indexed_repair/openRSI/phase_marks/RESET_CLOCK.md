# Does a change of sender cost energy inside the source?

**2a and 2b · OW-26 and OW-27.** At each receipt observer 10 can answer one question. Did 3 or 23 pay me last? [Ten intervals](QUIET_CUT.md) on opening 1486 change that answer in both priorities. A payment from outside the six workers cannot be in flight towards them in any of those intervals. A drive coupled to the workers can still pay for the entire change. Here is a comparison of two binary frequencies that could detect a contribution from inside, even with such a drive. The endpoints are measured. The intervention, energy interpretation and gravitational transfer remain open.

## The records

Use the 104 contrast funded at 10 after first clearance. On 10's own receipt count, start at 1, 2, 14, 15, 16, 27, 31, 37, 38 and 39. End at the next receipt each time. There is an intervening issue in every case. The last sender changes in 12 of the 15 eligible gaps in ordinary priority and 13 in reversed priority. The list gives the intersection. All 72 books per priority agree. No private grant count or phase display enters the answer.

For a repetition fix the priority and the above list in advance. Read **the same sender bit** at every stop. Score one for the destination sender of that interval in the original book, zero for the other. Do the scoring after the measurement. Never send the destination or the stop number to the detector. Check the endpoints on fresh repetitions. The result concerns this selected list alone.

## The proposed comparison

Use a finite quantum description on the six workers S and their complement B. Include controls. Compare durations in observer 40's units by a calibrated stationary transfer. In gap i of duration $u_i$ let $t$ run from zero to $u_i$. The two sender answers on S must be one fixed physical measurement. Write P for the projector scoring one in this gap. Let H be the possibly varying generator of the *undisturbed* description. Fix an independent exterior preparation $\tau$ and define
$$
 A_0(t)=\operatorname{tr}_B[(I\otimes\tau)H(t)],\qquad
 A(t)=A_0(t)-\lambda_{\min}(A_0(t)) I .
$$
This defines a positive operator. It does **not** prove that observers weigh its expectation as source energy. In particular the choice of exterior preparation, split, energy reference and generator must all be justified independently of the release.

Choose a gap uniformly among the $N=10$ gaps, then a fraction of that gap uniformly. At the resulting stop use matched independently prepared copies.

* On the first read the bit immediately. Call its probability of scoring one p.
* On the second retain the local state at the stop, isolate it and evolve with the **frozen** $A(t)$ for the remaining duration $v=u_i-t$. Then read the bit. Call the probability q.

One replacement of B need not implement this hold. Validate the operation separately. It suffices to bound its error on the reading. Require the sampling and remaining duration in 40's units up to a common gain. Ordering the receipts gives neither. The intervention is on a copy. Its cost is excluded from the energy inferred for the original.

## A finite bound

Let $\bar p,\bar q$ be the two observed probabilities averaged with the above weights and $F(p,q)=\sqrt{pq}+\sqrt{(1-p)(1-q)}$. On the original preparations,
$$
 \sum_i\int_0^{u_i}\langle A(t)\rangle\,dt\ \ge\ N\hbar L,\qquad
 L=\tfrac43(1-F(\bar p,\bar q)).
$$

Indeed, purify the local state at the stop. Its overlap z with the held purification is the expectation of $\exp(-ivA/\hbar)$. Resolve the overlap into the two answers and apply Cauchy–Schwarz to obtain $\Re z\le |z|\le F(p,q)$. For $x\ge0$ one has $1-\cos x\le 3x/4$. The first interior minimum of $3x/4+\cos x-1$ occurs at $\pi-\arcsin(3/4)>3.14-0.9$, since $\sin(0.9)\ge0.9-0.9^3/6>3/4$. There the value exceeds $3(3.14-0.9)/4-1-\sqrt7/4>0$. Later minima are higher. Apply this to every excitation. Hence
$$
 1-F(p,q)\le 1-\Re z\le 3v\langle A(t)\rangle/(4\hbar)
 \le 3u_i\langle A(t)\rangle/(4\hbar).
$$
Average within each gap and then across gaps. Cauchy–Schwarz on each square root gives $\overline{F(p,q)}\le F(\bar p,\bar q)$. This proves the bound without a derivative, an absolute energy meter or a spectral width. For uncertain readings maximize F over the joint allowed probabilities including sampling, stop, hold and detector errors. If only marginal intervals are available and they overlap, equal probabilities are allowed and the bound is zero. A joint confidence region can still exclude equality.

### A rate alternative

With resolved initial slopes one can replace the hold by one instantaneous replacement. Now sample uniformly in **total duration** over the same union of gaps. Define $U_\alpha=\exp(i\alpha P)$. Apply $U_{-\pi/4}$ at the stop, replace B with $\tau$ independently and measure the initial rate r of scoring one under H. For $z_0=\langle PA(I-P)\rangle$ on the undisturbed trial,
$$
 \hbar r=2\Im(e^{i\pi/4}z_0),\qquad
 \langle A\rangle-\langle U_{-\pi/2}^\dagger A U_{-\pi/2}\rangle
 =2\Re[(1-i)z_0]=\sqrt2\hbar r.
$$
The product preparation gives the compressed generator for the initial slope. Positivity bounds the difference above by $\langle A\rangle$. If the mean undisturbed rate is $d=\sum_i\Delta p_i/\sum_i u_i$ and endpoint errors are at most $\epsilon<1/2$, one may use $L=\sqrt2(1-2\epsilon)\max(0,\bar r/d)$ instead. A common rate gain cancels. Require bounds on phase error and derivative error. Never add the two bounds.

## A control with identical undisturbed readings

Take the nontarget and target as the two basis states in that order. Let $H_0=\pi\hbar Y/(2u_i)$ with Pauli Y. Compare $H_0\otimes I$ and $H_0\otimes Z$ with the exterior spin initially in the positive Z state. In either model the entire undisturbed curve is $p=\sin^2(\pi t/(2u_i))$. Choose $\tau=I/2$. In the first model A generates the local rotation up to a scalar. In the second A vanishes. In this example a flip X on the exterior halfway through the remaining time implements either hold on S. Only the second rotation reverses.

| Synthetic control | Mean at stop | Mean after hold | Bound L |
|---|---:|---:|---:|
| Local rotation | 1/2 | 1 | $4(1-1/\sqrt2)/3>0.39$ |
| Exterior drive | 1/2 | 1/2 | 0 |

Even the full undisturbed probability curve cannot certify this assignment. No conclusion about the total energy of the second example follows from its zero lower bound.

### Which operations can distinguish the drives?

The [ordinary service](../../RULE.md#2a--local-measurements) records transfers and local clock marks. Its reserve and release controls vary the admitted work. They do not implement a coherent sender phase or hold the generator fixed while decoupling the complement. A [paired change of the input](COMPLEMENT.md) tests a different premise.

In fact, suppose the class of effective descriptions permits one extra unobserved two-level control C outside the region. Initialize it in the positive Z state. Replace any H by $H\otimes Z_C$ and let all tested operations act trivially on C. The occupied block is identical to the original evolution at every instant. Inducting over operations preserves every joint probability, including those under adaptive choices of grants and stops. But with exterior reference $\tau\otimes I_C/2$ the new compression vanishes. A scalar shift to put the full generator above zero has no effect after subtraction.

This is an ambiguity of that enlarged description class, with no change of service rule or claim about an extra physical spin. It also identifies the scope of the proposed control. Resetting only the old B, leaving C untouched, would fail to test this alternative. To infer the assigned cost one must establish which degrees of freedom the intervention covers, or derive a constraint excluding hidden conditional drives. In particular, the local cost defined by compression alone is not invariant under agreement on the available comparisons.

## What 40 could predict for 19

Keep the [source and transfer premises](FALL.md#the-physical-premises) and replace the autonomous clock hypothesis by the comparison above. Require [independent coverage](../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs) $G\langle A(t)\rangle\le Z=M/F_{40}$ on the original trials. Use light speed one and $\ell^2=G\hbar$. With positive L, the ten gaps lie in disjoint interiors inside the seven return windows. The $2j=14$ band crossings of minimum duration D are separate. Thus 40's duration T from receipt 1 to 22 satisfies
$$
 T\ge 2jD+NL\ell^2/Z.
$$
For the [tangential pilot](FALL.md#eliminate-the-unknown-scale) with the stated spacing and bearing inequalities, $D/Z>2.411$ and $gD^2/Z\ge2/3$. The same optimization gives
$$
 T^2>8j(2.411)NL\ell^2,\qquad gT^3\ge18j^2 NL\ell^2 ,
$$
where g is 19's initial inward proper-distance acceleration of a released probe. The **synthetic** local response would require $T>22.9\ell$ and $gT^3>3439\ell^2$. These are resolution targets. They do not establish a physical pilot, an inverse-square law, a value of G or a measured fall on 1486.

Run **python3 -IBS reset_clock.py**. The [replay](reset_clock.py) checks the signed gaps, the algebra of the controls and conservative constants. The hold frequencies are still to be taken.
