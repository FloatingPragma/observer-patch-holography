# Can a neighbour distinguish a slow signal from a changed detector?

Home 0 compares the decisions of homes 5 and 2. Sending fewer negative decisions preserves the sum of their positive frequencies. A different request changes that sum, even when the response oscillates at the same frequency. The [two-query witness](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1692-L1704) distinguishes these changes.

[Plan](CLOCK_PLAN.md#2a--distinguish-fewer-turns-from-a-different-generator) · [Apparatus](modular.py) · [Books](modular.json) · [Tests](test_modular.py)

This experiment uses Janus Balance. Janus is the reference repair law. The final law remains open.

## 1 · The changes are triggered by delivered packets

Use the [six disjoint groups](clock.py) on the 20 home screen. Each source sends a sequence of decisions. In each group the two neighbouring detectors open on input 5. Their first questions have effects $E=P_5$ and $P=P_4$. Both keep the signed reset on port 5. On receiving a negative product at port 3 a detector changes its question about axes $(0,1)$ in order. A negative product at 11 uses $(8,9)$. Otherwise the question stays unchanged. These assignments specify the instrument. The next comparison uses only the setting, the stored sign and the ordinary private switch.

Each source receives the two replies one local delivery later. It records the opening decision and thereafter the product of successive decisions for each detector. This compensates the signed reset exactly as in the [two-frequency experiment](CLOCK.md). Each sign has a probability of being positive. Call these $p_E,p_P$, and write their means as $x=2p_E-1$, $y=2p_P-1$. The sum $W=p_E+p_P$ can exceed one because the questions are on different neighbours.

## 2a · Recover the invariant and the reference

Write $g=u_4\cdot u_5=1/\sqrt5$ and $s=(1+g)/2$. The [native sign table](DERIVATION.md) gives equal and opposite projections of 4 and 5 on each of 0 and 1, but equal projections on each of 8 and 9. Thus the first word fixes the axis $u_5+u_4$ and the second fixes $u_5-u_4$. Both words have angle magnitude $\alpha=\arccos(-3/5)$ by the two half turns. On the qubit effect algebra these are the axes of $E+P$ and $E-P$. The angle comes from the operation. Neither a Hamiltonian nor a fitted frequency is an argument to the service.

For $n$ changes write $c_n=\cos(n\alpha)$. Split $u_5$ into $(u_5+u_4)/2$ and $(u_5-u_4)/2$. These components are orthogonal with squared lengths $s,1-s$. Project the changed questions back onto $u_5$.

| Received negative at | $x$ | $y$ | Invariant |
|---|---|---|---|
| 3 | $s+(1-s)c_n$ | $s-(1-s)c_n$ | $W=1+s$ |
| 11 | $(1-s)+s c_n$ | $-(1-s)+s c_n$ | $p_E-p_P=1-s$ |

The first invariant survives any common reassignment of the step, including random numbers of steps. The second gives $W-W(0)=2[p_P-p_P(0)]$ as in the paper with generator change $d=-2$, up to the overall choice of rate for each generator. The invariants are identities of complete signed response vectors before reading them on the specific input. The [enumeration](test_modular.py) checks the predictions for both possible previous signs.

**A reference from the same questions.** Let $R$ be the first change acting on effects. The invariant part of $E$ has a second exact realization,

$$
\sigma_0=\tfrac12(E+P)=\tfrac38 E+\tfrac5{16}R E+\tfrac5{16} R^{-1} E .
$$

Indeed $3/8+(5/8)\cos\alpha=0$, so this combination removes the transverse component. It also equals the limiting average of $R^jE$ by summing a geometric series. It is the unique fixed projection of that particular starting question under this average. Operationally it is the equal mixture of the native preparations 5 and 4 under the [single-input trace representation](DERIVATION.md#2b--the-event-algebra-on-a-fresh-input). The running instrument can measure the effect combination. Selecting this stationary reference is an extra convention.

The eigenvalues are $(1\pm\sqrt s)/2$, both positive. The logarithmic gap is

$$
L=\log\frac{1+\sqrt s}{1-\sqrt s}=2.517006\ldots
$$

Conjugation $\sigma_0^{-iu}A\sigma_0^{iu}$ rotates the transverse components about the fixed axis by $Lu$. Therefore the principal magnitude per negative report is $\alpha/L=0.879735\ldots$ in **this reference's modular units**. The full action on three independent questions distinguishes the direction of rotation. The two displayed frequencies alone do not. Integer steps cannot distinguish additional complete turns. A different stationary polarization on the same axis changes $L$ without changing the two observed responses. There is no identification here with the modular state of a spatial ball.

## 2b · Held readings

Each preparation has 512 independently seeded complete books. The groups give 3,072 sign pairs per delivery. The ordinary source starts on 0 and always asks 3. The second starts on 0 and alternates 0 and 3. The third starts on 8 and always asks 11. These are sharp questions on the source's retained axis, so the first and third give a negative product every time. The second starts positive and alternates, advancing the detectors only on every second report. All three send just as many reports. Each source sees all six pairs of readings by final delivery. The [independent replay](audit.py) rebuilds each instrument from that home's delivered prefix.

Use the opening and first change of the first preparation to estimate $g=y_0$ and $\cos\alpha=(x_1-y_1)/(1-g)$. From the books these give $L=2.5564$, $\alpha=2.2380$ and principal magnitude **0.8754**. With the conservative propagated bound the interval is **0.7359 to 1.1570**. The remaining readings test the predictions from the law. Nothing is fitted to the held responses.

| Preparation | $W$ at opening | $W$ after four reports | First detector mean after three |
|---|---:|---:|---:|
| Ordinary | 1.73275 | 1.73112 | 0.97917 |
| Fewer triggers | 1.73372 | 1.72786 | 0.57031 |
| Different axis | 1.72819 | 0.38704 | 0.95117 |

For 36 sign means use $\epsilon=\sqrt{2\log(72/0.05)/3072}=0.06881$ rounded up, a simultaneous 95 percent bound by Hoeffding under the independent ticket model. No independence across times is needed. The largest observed deviation from the exact formulas is 0.02394 rounded up. For the calibration vary $y_0$ by $\epsilon$ and $x_1-y_1$ by $2\epsilon$, intersect the cosine interval with $[-1,1]$ and propagate the extrema through the angle, gap and ratio. Each $W$ has the same radius $\epsilon$. The decrease of 1.34115 on the third preparation exceeds $2\epsilon$, excluding any common retiming of the first response with those questions fixed. The difference of 0.40886 on the held first detector in the first two preparations also exceeds $2\epsilon$. The slower response is explained completely by the visible difference in trigger counts.

**Boundary.** The instrument supplies the choice of question changes. Waiting longer between the very same reports cannot affect any answer. A different detector axis and fewer triggers are distinguishable. Slower physical propagation and extra dwell with identical deliveries are still tied. Establishing an independent proper duration requires a comparison sensitive to that distinction. No gravitational clock shift, particle frequency or mass follows.
