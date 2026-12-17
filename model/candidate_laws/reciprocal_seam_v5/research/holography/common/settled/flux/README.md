# The BD current predicts a transfer to the next pair of pulses

**2a · Same source.** Continue the [matched BD experiment](../journey/QUANTUM.md) one pass. AC and BD then have **opposite exchange-action slopes of −0.03472616 and +0.03472616 radians**. The initial BD action has zero slope. Marking B versus D removes the transfer. From D's previous count, the prediction for C is 0.315 fewer neutral detections per thousand attempts. A fresh simulated comparison gives 0.312 fewer.

**2b · Stress test.** The entire first variation of this regional entropy is a positive linear combination of occupation and three calibrated pulse actions, taken on two consecutive visits of the arms. This gives the current an operational meaning. A single uniform boost coupling to the odd current, or one unweighted net transport between visits, misses an independently accessible entropy change. The two-visit formula uses actual activation costs. Its weights come from the reference record, with no claim that a proper spatial integration prescribes them.

[Plan](PLAN.md) · [Release and certificates](current.py) · [Recorded inputs and outputs](readings.json) · [Controls](test_current.py)

## The matched records

Level 202 shot 0 of v5 job `20261216-v5-r13952-02`. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Use the [eight-home reconstruction](../ledger/README.md). Add 1600534000 to the following names.

| Index | 3 | 4 | 5 (C) | 6 (A) | 7 (B) | 8 (D) | 9 | 10 |
|---|---|---|---|---|---|---|---|---|
| Home | 550 | 729 | 731 | 730 | 777 | 782 | 783 | 780 |

Contact $j$ joins $j$ to $j+1$. The ordered layers are $(3,9,6),(4,8),(7,5)$. Keep the four sharp primary alternatives and the four additional choices with one initial unmarked AC and BD pulse, including their separate primary records. The initial electric field on 9 is +4. No external site participates. The archive supplies one primary outcome. Repeated shots, the extra pulse and the following selections are follow-ups.

On pass two, just before the AC and BD layer, require zero charge at C,A,B,D. This event has probability $g$. Use the conditional readings $(N,X,Y,Z)$ of the [regional detector](../journey/QUANTUM.md) with $Z=B-D$ and $Y=2\,\mathrm{Im}\sum\overline b_i d_i/g$. On the copies for the continuation, select vacant A and C without distinguishing B and D. This selects the occupied BD block. Count the rest as zero, retaining normalization by $g$ throughout. For predictions per attempt multiply by $g$. No further selection on the intervening motion is required.

## A transport calculation from endpoint records

Use $k=\pi/4$ and the [independent phase calibration](../ledger/README.md#the-pulse-beside-a-charge-independently-of-entropy). Actions below are divided by $k$. For the occupied block a blank pulse maps $(X,Y,Z)$ to $(X,Z,-Y)$. Thus the pass-two BD action is $e=N-X$, and the neutral scores at B,D after the pulse are
$$
 b=(N-Y)/2,\qquad d=(N+Y)/2 .
$$
Continue on the ordinary list. A is vacant. The next AB action is $b$, and its transfer gives A a neutral with probability $b/2$. Thus an **actual boundary crossing** is decided by a single local report at A. In particular the across-AB change of the [available marker action](../ledger/README.md#two-actions-and-one-flux) is $kb/2$ towards A. This quantity is distinct from the whole AB activation.

To compute the next arm actions, the exchange of a positive neighbour with a zero-charge stock has probability
$$
 p=\left(k\frac{\sin u}{u}\right)^2,\qquad u=\sqrt{k^2+1/216^2}.
$$
The neighbours at 4 and 9 initially have positive charge. Their earlier colour exchanges preserve that fact. At the middle layer, C acquires charge with probability $p$ and D with probability $p$, regardless of whether D held the neutral. The no-transfer amplitude into D is common to the B and D alternatives. Exterior colour assignments can interfere without changing these statements.

* At AC the pre-pulse stock at C is a positive single or vacant. A is neutral or vacant. A swap of unequal stocks has no coherent partner. The activation is diagonal here.
* At BD a positive D also has no exchange partner in the incoming support, since B is never positive. In the remaining branch the blank AB contact multiplied B's amplitude by $(1-i)/2$. The real exchange quadrature is then $(X-Z)/2$ before the common survival factor $1-p$. The BD occupation on that branch before this factor is $b/2+d$.

Writing $L,R$ for these new AC and BD actions gives
$$
 \boxed{\quad L=pN+(1-p)\frac{N-Y}{4},\qquad
 R=pN+(1-p)\left[\frac{3N+Y}{4}-\frac{X-Z}{2}\right].\quad}
$$
The BD reading can be obtained independently of this prediction. On separate copies count the positive D cases. In the zero-charge block use [the AB analyzers](../journey/QUANTUM.md#the-regional-record) with one and three AB visits before BD. When BD is occupied A is vacant in that block. Keep losses to A. The replay checks this detector against the exchange operator on every input.

**Held comparison.** The original matched direction has $g'=N'=X'=Z'=0$ and $Y'=0.35371512955$. Hence $L'=-(1-p)Y'/4=-R'$. The signed shift of the AC activation is exactly $1-p$ times the shift of the available marker action crossing AB. A positive neighbour already activates AC even against vacancy. Recording B versus D at the guard sets $X=Y=0$ and removes both later action slopes in this comparison.

**Work accounting.** The electric slope vanishes between the initial and final arm observations. Only the two outer charge transfers can change the field squares and their probabilities are fixed per occupied input. The total activation slope vanishes at both observations. During each layer its own generator is conserved. At a change of active contacts subtract the old generator expectation from the new one on the same output. The three work slopes, including outer colour exchanges, are −0.23786503, +0.23786503 and 0 radians per unit mixture change in the full calculation. Their sum vanishes. These are different local operations with nonzero intermediate work. This calculation supplies no local split of that work into a conserved spacetime tensor.

## C checks the prediction on its own clock

C asks for label 4 after its **next** AC contact, on pass three. At C's current AC contact, on pass two, the occupied-BD branch has A,C empty. No sharp question is inserted en route. Conditional on a neutral having reached A, the transfer to C is fair against vacancy and has probability $p$ against a positive charge. Hence
$$
 P_C=\big[(1-p)/2+p^2\big]\,b/2 .
$$
For the matched preparations at $\epsilon=\pm0.1$ the difference per attempt equals $-[(1-p)/2+p^2]/2$ times D's previous detection difference. The exact prediction is −0.000315713. The [earlier independent D sample](../journey/held.json) predicts −0.000314922 with propagated allowance 0.000118987.

The full eight-home evolution gives 1,274,275 and 1,106,816 simulated C hits for $2^{29}$ attempts per setting, seed 202612171204. The difference is −0.000311917 with allowance 0.000164392. For two independent proportions with equal sample size $M$, the two-sided Hoeffding error is $\sqrt{\ln(2\cdot10^6)/M}$ at risk $10^{-6}$. Together with the prior allowance the union risk is at most $2\cdot10^{-6}$. This checks law predictions using simulated counts. The two clocks are linked by the offers and the matched preparation, without a shared duration.

## All first variations, including the ones a boost misses

At the uniform reference let $k_N,k_X,k_Y,k_Z$ denote the [four measured modular coefficients](../journey/QUANTUM.md#which-change-enters-the-first-law). Invert the pulse readings with
$$
 X=N-e,\qquad Y=N-4(L-pN)/(1-p),\qquad
 Z=X+2[L+R-(1+p)N]/(1-p).
$$
Substitution gives, to the displayed precision,
$$
 \boxed{\delta S=0.646196330\,\delta N+0.004243556\,\delta e
       +0.053813328\,\delta L+0.006621710\,\delta R.}
$$
The first term can use the calibrated marker availability $kN$ divided by $k$. The other three are the coherent exchange actions in the same units. All coefficients are positive at this reference. The formula is an exact change of observables before rounding. Its validity is for a tangent of the conditional register, without assuming that the four weights are independently selected physical volume weights.

Hold the three input group totals and $g$ fixed. The map to the four joint moments has full rank. Its eight-row determinant, including the constraints, is enclosed away from zero by $6\,10^{-11}$. For $1/8+\epsilon v_i$ all the [directions](readings.json) have $|v_i|<1.001$, so both signs at 0.1 are admissible. The extra rows hold $N$ and $e$ fixed.

| Change | $Y'$ | $Z'$ | $S'$ in nats |
|---|---:|---:|---:|
| Original | +0.353715 | 0 | −0.002087 |
| Imbalance alone | 0 | +0.513536 | +0.000850 |
| Fixed first net transfer | +0.271198 | −0.271198 | −0.002049 |

The second row excludes any uniform source depending only on occupation, exchange action and odd current. The third excludes substituting the one-pulse net transfer $(Y+Z)/2$ for that current. In fact, the isolated integer visits rotate the two quadratures by quarter turns. Any single difference in D occupancy between whole visits has coefficient ratio $Z:Y$ in $0,\pm1,\infty$ or vanishes. The modular ratio lies strictly between −0.29 and −0.27.

**Can the later pair alone supply the energy?** On a fourth matched preparation set $N'=Y'=0$ and $X'=Z'\simeq-0.233105$. Then $L'=R'=0$ and every listed position and activation forecast after the initial BD comparison is unchanged, yet $e'\simeq0.233105$ and $S'=+0.00098919$. Even an arbitrary weighting of just the two later arm actions misses this variation. More generally the map between $(N,X,Y,Z)$ and $(N,e,L,R)$ is invertible and every coefficient of the latter in the entropy derivative is nonzero. Each of these four readings is necessary **within this choice of channels**.

**Can the odd term be a boost?** On an isolated pair $H=k(N-X)$, and $P_D=(N-Z)/2$. The calibrated generator gives $i[H,P_D]=kY$ in pulse units. A symmetric endpoint energy assignment $h_D=\{P_D,H\}/2$ gives $i[H,h_D]=k^2Y$. This is a possible energy-current convention. It does not commute with $H$ and it is not a conserved translation generator. The assignment permits negative local readings. Any positive operator split of the rank-one $H$ into two parts makes each a multiple of $H$, giving zero current.

There is also a conditional speed check. Suppose a proper pulse takes $\tau$, separated endpoints are $d$ apart, and $c=1$. Use the above energy assignment with no unseen rest contribution to the current. If global momentum is the time derivative of the energy dipole on this isolated pair, $P=d k^2Y/\tau^2$. A uniform term $\beta(H/\tau-vP)$, even with separate $N$ and imbalance terms, requires
$$
 |v|\,d/\tau=|k_Y/(k_X k)|=1.2732395\ldots .
$$
This fails if the pulse is causal across those endpoints with $d/\tau\le1$ and the boost is subluminal. The identification of those times, energies and boundary conditions is extra. Rest terms, a different local stress assignment, and forces from an open boundary remain available. No proper boost velocity is inferred from the record alone.

## Verification

The script checks all eight inputs with sparse exponentials on 1,680 words. A second pre-guard calculation uses 208-bit intervals to certify the tangent rank, controls, pulse predictions and modular coefficients. The continued sparse evolution agrees with the analytic predictions within $2\,10^{-13}$ per trial channel.

From RER run

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.flux.current
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/flux
```
