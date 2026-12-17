# Two first-hit bins predict the sender's clock

**2a · Local measurement.** On the charged [fork 204 release](../journey/PLAN.md), the two earliest bins in each competing detector's first-hit record predict the first direct acknowledgement on the sender's own clock. The prediction passes on **88 arms of 44 cuts**, including both passive ends. Receivers can have different constant efficiencies. Six cuts need one shared detector from a second cut to determine orientation. No path length, return count, clock origin at another home or transfer gain enters the inverse.

**2b · Shared geometry.** Two qualifying deliveries of the same neutral give opposing senders and five interior markers. They agree on four equal optical intervals if their answers are radial light and both senders share each marker's delay. Under an additional equal **proper** interval calibration this selects flat over positive static de Sitter curvature at exact timing, even with an unknown centre. Without the proper ruler there is an explicit de Sitter description at every curvature.

[Plan](PLAN.md) · [Reader](bins.py) · [All cuts](readings.json) · [Checks](test_bins.py) · [Lean](Chronometry.lean)

## Registration and detector

Use v5 job `20261216-v5-r13952-02`, seed 2026120202, shot zero, [Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [archive reader](../returns/survey.py) verifies the [bounded extraction](../returns/sites.json), seven opening records and 28 placements. The first-receipt distance bound saturates along the whole line. The [charged reconstruction](../journey/electric.py) checks the two ends of each enrolled link. Add 1600534000 to seats 3 through 10 in order

    550   729   731(C)   730(A)   777(B)   782(D)   783   780

Contact j joins seats j and j+1. The outside seats at the two passive detectors 2 and 10 are 556 and 774. Freeze the exterior. The archive gives four +1 charges in thirds at 3,4,9,10, vacancy at C,A,B and the only neutral single at D. The field to the right is +4 at link 9, zero elsewhere. On fresh matched primaries with the same blank EA guard keep both alternatives AC and BD. Within each side the final position is fair. The archive contains a single primary result. All continuing readings here are **calculated follow-ups** under the [v5 sharp instrument](../../../../../SPEC.md#release-and-detection).

On every visit read load and charge sharply, including the incoming marker when present. Repeat the local order represented by 3,4,9,8,2,10,6,7,5, with passive reads at 2,10. Disjoint operations commute. A pair numbers **all** its own appointments, including empty ones. List ranks fix precedence only. Dispatch zero is the primary position write at 5 or 7. On other copies follow the first two direct steps from 5 to 3 or from 7 to 9. On arrival start a new sender clock at that encounter. The conditional acceptance on either side is .249998135833. Preserve the intervening charged history. No common clock or reset of the neighbours is used.

For each sender x choose one competing detector on either side. Record which first sees the signal before acting. A receiver indexes this event by its own appointment, using the same local opening on matched trials. Ignore any common index shift. Count hits at its earliest possible bin and the next appointment, with probabilities P₀ and P₁. Idle appointments matter. Erasing them maps every first detection to bin one and gives the same false pair of lengths (1,1) even at (3,5).

## An inverse robust to the moving charges

On any incoming record the next tagged contact is the adjacent one on the chosen side. If it is an absorbing detector, the outward trial ends. The single-link two-word block gives swap probability
$$
 p_J=\left(g\sin w /w\right)^2,\qquad
 g=\pi/4,\quad w^2=g^2+(J/216)^2,\quad J=|\Delta(F^2)|.
$$
After each marked step the cut charge gives the signed field. Hidden +1 colours can permute without changing this probability. Where the reports differ the two maps on colours are a scalar times identity and a scalar times a permutation, and where they agree no visible transfer occurs. The [electric reader](../journey/electric.py) bounds the probabilities to $10^{-14}$ by ball arithmetic. On all 280 possibilities the probability of **either direction** at a tagged encounter lies in $[(1-\eta)/2,(1+\eta)/2]$ with $\eta=0.00061$. The [independent test](test_bins.py) exponentiates each full release layer with the registered generator and checks the marked transition probabilities to $2\,10^{-13}$.

**Electric control.** On the two new dispatches the immediate passive choices at 2 and 10 have probabilities .499996271665 and .499698076280. The receiver at 3 sees an electric price numerator 1 for the exchange, while 9 sees 9. Replacing the +4 in the reader by zero predicts the first probability on both. Thus the charge effect is detectable while its impact on the clock inverse is bounded.

**Two-bin theorem.** Let d count contact intervals to this detector and e to its rival. Until first detection every neighbouring traversal and its reverse add one full cycle in any cyclic order. A path with d+2k tagged moves to the detector therefore lands k detector appointments after the direct path. This follows by cancelling adjacent backtracks. There is one direct word and exactly
$$
 w(d,e)=d-\mathbf1_{e=1}
$$
first-hit words one appointment later. Insert the single wrong turn before any of the d forward steps. The initial wrong turn is forbidden if it immediately hits the rival. Hence
$$
 w\frac{(1-\eta)^{d+2}}{(1+\eta)^d}\le \frac{4P_1}{P_0}
 \le w\frac{(1+\eta)^{d+2}}{(1-\eta)^d}.
$$
This uses conditional bounds throughout. It permits arbitrary changes in the charged surroundings and a common gain on both bins of a given detector. For $d\le7$ the ratio differs from w by less than .069. The largest calculated shift is .00074922. Rounding both ratios recovers the two lengths, except that (1,2) and (2,1) both give (1,1). [Lean `invert`](Chronometry.lean) proves this ambiguity is exhaustive. Resolve those six cases from the same receiver on another cut with the same dispatch. The two remote clocks suffice without the charge reports or paths entering their distance decoder.

## A held local answer

Continue on matched copies. After the first hit require every remaining tagged choice to head back toward x. Match these trials by their sharp reports. Read x at the first incoming answer. For an active detector the return uses d choices including the turn there. At a passive end the signal waits for the last active contact to repeat, then needs d−1 choices. Thus on a direct outward path the first answer occurs at **sender appointment d**. For the passive case the d−1 forward and reverse pairs plus one repeated contact give exactly d. Each outward backtrack adds one to both local indices. This timing identity is pathwise. It needs no fair-coin assumption.

The earliest and next answer probabilities Q₀,Q₁ obey the same ratio bound with d in the exponents replaced by the total number of direct choices, $2d$ or $2d-1$. The bound is .130, maximum observed deviation .00080180. All 88 rounded ratios repeat. Also $-\log_2(Q_0/P_0)$ recovers d or d−1 within .000866 in the full-efficiency calculations. This resolves the missing choice at a passive detector. Treating the passive detector as an active reflector would halve the leading probability up to the bounded charge correction. The smallest Q₀ is .00012197. The clocks contain different information. From AC to 2 and 10 the earliest detector indices relative to dispatch are 2 and 3, the inverse predicts 3 and 5, and the sender's answers are at 3 and 5.

**Resolution.** These are probabilities, without sampling error. Each positive P bin is at least $[(1-\eta)/2]^9$. With $2^{26}$ independent accepted, full-efficiency shots per cut, multiplicative Chernoff and a union bound over 176 bins give relative error below .027 except with probability $10^{-11}$. Then even the extreme inflated ratio differs from its integer by at most $(7+.069)(1+.027)/(1-.027)-7<.5$. With $2^{19}$ fresh accepted trials per cut the chance of missing any earliest answer is below $2\,10^{-12}$. For the electric control $2^{29}$ accepted trials on each side suffice for simultaneous absolute error .00014 with failure probability below $4\,10^{-9}$. Lower efficiency changes the sample budget. A timing-dependent gain, an unmonitored release or unresolved neighbouring bins may defeat the inverse.

## Opposed clocks and a curvature test

Use the qualifying contacts 3 and 9 as senders. The competing detector is the passive end behind the sender. Keep markers 5,6,7 for calibration and 4,8 for a held comparison. The direct-answer times are

| Sender | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|
| 3 | 1 | 2 | 3 | 4 | 5 |
| 9 | 5 | 4 | 3 | 2 | 1 |

Test a common static radial light interpretation. For marker $z=j-6$ let $F_z$ be its signed optical coordinate and $c_z$ its unknown turnaround delay in shared optical units. Allow independent positive inverse clock rates p,q and arbitrary sender offsets a,b, absorbing the round-trip factor. The predictions X,Y obey
$$
 pX_z=a+F_z+c_z,\qquad qY_z=b-F_z+c_z.
$$
At exact timing subtraction forces $2F_z=3(p-q)+(p+q)z-(a-b)$. This tests equal **optical** increments independently of all five delays and both gains. It requires the two preparations to share these marker responses and geometry.

For equal proper intervals $\ell$ along a static de Sitter diameter put $\alpha=H\ell$. Light propagation on a rest slice gives $dF/dz=\sec(\alpha(z-h))$ in interval units, with centre h anywhere keeping the whole panel in the static patch. Set
$$
 f(t)=\operatorname{atanh}(\sin(\alpha t))/\alpha,\qquad
 \rho=f(2)/f(1)-1>1.
$$
For a centred chart the outer held interval is $\rho$ times the inner one. Off-centring can only increase the ratio of the total two outer intervals to the two inner ones. Indeed the sum of the integrands at t and −t is
$$
 \frac{2\sec(\alpha t)\sec(\alpha h)}
 {1-\tan^2(\alpha t)\tan^2(\alpha h)} .
$$
Relative to the centred weight its factor is increasing for $0\le t\le2$.

If each predicted appointment may err by $\epsilon$, subtract as above at ±1 and ±2. With $T=p+q$, $u=F_1-F_{-1}$ and $v=F_2-F_{-2}$ one needs $|T-u|\le T\epsilon$, $|2T-v|\le T\epsilon$ and $v\ge(1+\rho)u$. Thus the sharp minimax error is
$$
 \boxed{\epsilon_{\min}=\frac{\rho-1}{\rho+2}} .
$$
Equality uses the centred chart, both gains $3/[(\rho+2)f(1)]$, common offsets setting the centre to 3 and zero marker delays. [Lean](Chronometry.lean) verifies elimination, symmetrization, the bound and equality algebra. At $H\ell=.2$ the held outer interval exceeds the calibrated inner interval by **4.1821%**, with a best joint error **.01375** appointment. Half-appointment uncertainty admits this alternative.

**Remaining calibration.** The contact ruler is independently supported by the seven openings. To conclude proper curvature one must also know that those intervals are equal proper lengths and these first answers measure static radial light time. For example at any $H>0$ choose proper positions $s_j=H^{-1}\arcsin[\tanh(\lambda(j-6))]$ for any $\lambda>0$. They have exactly the measured uniformly spaced optical coordinates. Thus the comparison closes the contact-clock prediction while leaving this alternative to a proper ruler. It provides no direct measurement of cosmological expansion or gravity.

## Replay from RER

```sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/chronometry
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.chronometry.bins
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Chronometry.lean")
```
