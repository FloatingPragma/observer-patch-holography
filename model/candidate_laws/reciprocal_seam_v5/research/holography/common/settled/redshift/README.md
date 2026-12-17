# A clock that keeps running after first delivery

**2a · A recurrence on the same release.** The two senders of [the first-hit test](../chronometry/README.md) can each compare five local oscillators. A neutral delivered beside a vacancy can oscillate while its charged neighbours continue to act. On the specified exterior reports its local period is four. Delaying a direct answer by one measured oscillation costs **four appointments at either sender**, for all ten comparisons. Reading the intermediate positions removes the clock signal.

**2b · Static redshift.** Three distinct stationary markers with the same **proper** period and equal received periods exclude every positive static de Sitter curvature along a diameter. No equal proper spacings are needed. The experiment establishes equal periods on a shared exchange standard. Converting that result to equal proper periods is a separate premise. A spatial variation of physical clock units can exactly preserve every reading.

[Plan](PLAN.md) · [Experiment](period.py) · [Rates and simulated counts](readings.json) · [Independent tests](test_period.py) · [Lean algebra](Redshift.lean)

## How to read the clock

Use v5 job `20261216-v5-r13952-02`, Level 202 shot zero, seed 2026120202, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [archived inputs](../journey/electric.py) are fork 204 on seats 3 through 10, respectively 550,729,731,730,777,782,783,780 plus 1600534000. At the opening the four +1 charges in thirds occupy 3,4,9,10, the neutral finishes at 8 and the rightward field on 9 is +4. All other internal fields vanish. The archive contains one primary outcome. Use fresh conditional continuations on [the registered tree](../../../../../SPEC.md#release-and-detection) with the same electric guard and both primary branches. The isolation, measurements and selections are supplied.

Contact j joins seats j,j+1. Use the same [senders](../chronometry/bins.py) at x=3 and 9, qualified by direct delivery from contact 5 and 7 respectively. Each direct qualification has probability .249998136 conditional on its branch. Keep all seven ordinary contacts active, with 2 and 10 passive. Count all local appointments including empty ones. The ballot order supplies precedence. None of its ranks is an elapsed time.

1. At first direct delivery to y=4 through 8, require the neutral to meet a vacancy. Check its incoming side.
2. Compare fresh copies at different stops n. At y retain charge and electric records, leaving the neutral position unread until the end of its nth comparison. On each bordering contact during this wait require the **exterior** seat to read +1 both before and after. Read the rest of the exterior sharply. Each bordering journal then has n−1 intervening appointments. Even if x borders y, its exterior seat can write this report without learning the internal position.
3. Measure the position. On the incoming side resume sharp detection and require the direct return to x. Compare records to select these trials. Keep failed guards and all other outcomes. Read the first answer on x's appointments after its own dispatch.

**Why the oscillator survives.** The marker alternatives are (4,0) and (0,4), both with zero charge at each seat. At a neighbouring exchange against a +1, both see the *same* electric detuning. The retained +1 on the outside requires the no-swap term. It multiplies both alternatives by the same complex number. All other exterior gates see identical charges and fields, including when unobserved +1 colours permute. Thus every retained exterior tape acts by a common scalar or exterior operator. Inside, each y comparison acts up to common phase by
$$
 U=\tfrac12\begin{pmatrix}1-i&1+i\\1+i&1-i\end{pmatrix}.
$$
The [layer check](test_period.py) exponentiates the full 280-word generators, including the inactive electric terms, and verifies factorization to $2\,10^{-13}$. The guard calculation sums the changing exterior histories, including their losses. The conditional probability of finding the original side is $\cos^2(n\pi/4)$. The first four settings give $1/2,0,1/2,1$. The four-visit recurrence predicts the held settings 5 through 9. This is a discrete period, allowing phase aliases between visits.

For a direct reply, outward and reverse appointment gaps on each adjacent pair complete one cycle. Each extra interval between marker visits adds one entry at the sender. Thus the delayed answer is at $d+n-1$ for contact distance d. The reader counts the actual x visits on the outgoing, waiting and return segments. **No valid direct reply occurs at stops 2 or 6** under the guard. At stops 1 and 5 the recorded sender indices are

| Sender | Marker 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|
| 3 | 1→5 | 2→6 | 3→7 | 4→8 | 5→9 |
| 9 | 5→9 | 4→8 | 3→7 | 2→6 | 1→5 |

**Controls and resolution.** Marking positions at every comparison gives probability 1/2 at every stop. It restores an answer at 2 and halves the answer probability at 4. For an actual alternative at 3→6, keep the exterior fixed with seat 5 vacant and 8 positive. The vacancy attenuates just one of the two amplitudes by $(1-i)/2$. The stop-2 original-side probability becomes **1/6**, checked on the full gate blocks. The guard matters.

The smallest unconditional stop-5 direct reply probability after sender qualification is $3.04456\,10^{-7}$. For $2^{26}$ independent qualified copies per setting the chance of missing any of the twenty stop-1 and stop-5 replies is below $4\,10^{-8}$. The [simulated banks](readings.json) draw the joint outcome counts from the calculated probabilities, $2^{27}$ qualified copies per setting, seed 202612171156. For 3→8 the five direct counts were 55,410, 0, 1,135, 422 and 30. Their dates follow from the selected paths. These draws check resolution. They supply no separate experimental clock scale.

## Three rates determine curvature in optical units

Test stationary radial light, stable additive lags independent of wait, and a common apparatus across the two preparations. Let $F$ denote signed optical distance and $N=d\tau/dt$ the static lapse. The [opposing sender subtraction](../chronometry/README.md#opposed-clocks-and-a-curvature-test) gives $F_z=F_0+Lz$ at $z=y-6$ in units with light speed one. Indeed if p,q are inverse sender rates in half-round-trip units, subtracting the two readings multiplied by p,q cancels each marker delay and gives $L=(p+q)/2$. Proper spacings are free.

Let $D_{xz}$ be the sender interval per observed marker recurrence, and $P_z$ its proper duration. Then $2pD_{3z}=P_z/N_z$ and $2qD_{9z}=P_z/N_z$. The two panels must be proportional. In a static de Sitter patch, $N=\cos(Hs)$ in signed proper radial distance s and $dF=ds/N$. Integration gives $1/N=\cosh(H(F-F_*))$. Hence on either sender the five values $u_z=D_{xz}/P_z$, known up to common scale when relative periods are calibrated, must read
$$
 u_z=A\cosh(\kappa z)+B\sinh(\kappa z),
 \qquad \kappa=HL,\quad A>|B|.
$$

**A curvature reading with no constant-curvature fit.** For calibrated $u=D/P$ this detector also tests a more general static radial geometry. Assume a common smooth optical chart $N(F)^2(-dt^2+dF^2)$ along the diameter. With $h=\log N$, its connection has $\Gamma^t_{tF}=\Gamma^F_{tt}=\Gamma^F_{FF}=h'$, giving $R^t{}_{FtF}=-h''$. Take positive curvature for de Sitter. The time-radial sectional curvature is $K=-h''/N^2$. Twice integrating $(\log u)''=KN^2$ gives an exact finite reading at each of the three interior markers,
$$
 \log\frac{u_{z-1}u_{z+1}}{u_z^2}
 =\int_{-L}^{L}(L-|v|)\,K(F_z+v)N(F_z+v)^2\,dv .
$$
All three readings are zero on common proper standards. Any continuous K of one sign then vanishes across the marker panel. A changing sign can cancel. This only probes the time-radial plane. A flat accelerated chart $N=e^{aF}$ has a positive ordinary second difference of $1/N$ but gives zero here. The [checks](test_period.py) also integrate both signs of constant curvature independently. If $P_{\max}/P_{\min}\le B_0$ and received periods lie within $1\pm\epsilon$ of one common value, each integral has magnitude at most $2\log[B_0(1+\epsilon)/(1-\epsilon)]$.

**Exact inverse.** For the inner three readings l,m,r form $C=(l+r)/(2m)$. A constant triple gives flat. A finite positive-curvature solution exists exactly when $C>1$ and $lr>m^2$. Take $\kappa=\operatorname{arcosh} C$, $A=m$ and $B=(r-l)/(2\sinh\kappa)$. The determinant $lr-m^2=(A^2-B^2)\sinh^2\kappa$ proves both directions. The optical centre is $-\operatorname{atanh}(B/A)/\kappa$ in grid units. Predict the two remaining readings by $2Cl-m$ and $2Cr-m$. [Lean](Redshift.lean) verifies the inversion algebra and interval bound. Synthetic displaced positive profiles recover their supplied curvatures and a changed outer reading fails.

For equal proper periods the observed triple 4,4,4 gives $\kappa=0$ and predicts both held 4s in each direction. In fact a strictly positive cosh profile can have a given value at only two distinct positions. Two equal rates alone allow every positive curvature with centre midway. Thus three equal rates suffice for this exclusion even without a uniform optical grid.

## The exact remaining freedom

Equal exchange periods are measured here. The [isolated duration test](../optical/README.md) also calibrates active exposure in exchange units. Neither binds a complete recurrence to a position-independent proper duration. For any positive $H$ choose $F_z=Lz$ and $s_z=H^{-1}\arcsin(\tanh(HLz))$. Assign proper duration $2L N_z$ per appointment and $P_z=8L N_z$ per recurrence. Then both senders have $p=q=L$. Every direct date and delayed answer above is unchanged. Inverting the local frequency unit as the duration varies leaves the same recorded phases. This is a change of physical interpretation on identical v5 records.

**Sharp cost.** On the exact grid any such fit requires
$$
 \frac{\max P_z}{\min P_z}\ge\cosh(2\kappa).
$$
The farther end has argument at least $|HF_0|+2\kappa$ about the chosen centre, and the middle marker has argument $|HF_0|$. The lower bound is attained at the centre. Equivalently the least uniform relative deviation from a common received period for identical proper clocks is $\tanh^2\kappa$. At $\kappa=.2$ the alternative requires an **8.107%** max/min spread in physical periods or at least **3.896%** relative timing error with equal standards.

For an optical grid uncertain by $e\le1/2$ intervals, the same ratio is bounded below by $R=\cosh((2-e)\kappa)/\cosh(e\kappa)$ using the farther end and middle. If the true period spread is at most K and the normalized sender readings are each within $1\pm\epsilon$, then $R(1-\epsilon)\le K(1+\epsilon)$. For K=1 this gives $\epsilon\ge\tanh\kappa\tanh((1-e)\kappa)$. At half-visit uncertainty on each sender date, e=1/2 from the subtraction. The 4-to-56 comparison spans 52 appointments, so $\epsilon\le1/52$, formally resolving $\kappa=.2$ under equal standards. Its calculated stop-56 probabilities are all **below $6\,10^{-40}$**. This long comparison is a support theorem only. The ordinary four-visit comparison cannot resolve that curvature at half-visit precision.

## Replay from RER

```sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/redshift
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.redshift.period
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Redshift.lean")
```
