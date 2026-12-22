# Can clocks at both ends predict a signal?

The executable supplies the hand instruments, their Born probabilities and state updates, the coherent exchange and the squared-amplitude detector. The packet predictions are conditional on these choices.

**The two clocks predicted all 360 later address counts within the stated uncertainty.** A rule that uses only the sending rate at each contact missed 108. When two deposits have the same total at different separations, the [lowest beat](gap/README.md) resolves their separation. The contact network explains that difference.

On a [sphere with no opening spare](release/README.md), a fixed detector at home 5 measures the amount the repairs release and predicts what another recipient can spend.

The [direction of arrival](current/README.md) gives a second measurement without timing the returns. It predicts all seven withdrawals. The curvature of the angular beat gives a smaller amount, with five differences resolved.

The [two rest detectors](current/REST.md) exclude a common angular conversion for the three payments tested. Even so, a [comparison at home 5](null/README.md) weighs a packet by balancing the response to a deposit at 13 against a turn on the contacts. The contact law accounts for all fifteen shifts.

[Plan](PLAN.md) · [Rule and execution](run.py) · [Reading](reader.py) · [Checks](check.py) · [Published counts](contacts.gz)

Duet Joint changes the reflection of [Duet Cycle](../duet_cycle/README.md). It keeps the five slots, reserve balance and [Duet Rate](../duet_rate/README.md) questions. It is an experiment on a level 0 sphere. The final law remains open. The observations of [guided journeys on ordinary Duet](../../openwave/velocity/AXIAL.md) belong to that law. Here both participants' approvals enter a new transmission rule.

## 1 · Substrate

### One change to the local comparisons

The [angular clock test](../duet_watch/ruler/README.md) motivates distinguishing two readings of a beat. One is the angle traversed per exchange. The other is the size of the change in a unit amplitude between successive exchanges. For an eigenmode with angle $\omega$ this difference is $\epsilon=2\sin(\omega/2)$ on $[0,\pi]$. They agree to first order at zero. The design below calibrates the difference. It makes a separate, testable prediction for the angle.

Let $p_i$ be the chance of a ready reply on the upper hand at home $i$. Repeatedly compare the two ends of a stable contact until both approve on one attempt. On the prepared rays, the individual probabilities stay fixed. Count every ready, including both on the last comparison. The expected total $T$ satisfies

$$
T=p_i+p_j+(1-p_i p_j)T,\qquad
q_{ij}=1/T=\frac{p_i p_j}{p_i+p_j}.
$$

After a packet of $w$ halves leaves the sender, the log drop in the ready probability if a home collects it is $m=w/64$. Use the prices after debit, before credit. Choose the three contact weights and two idle weights

$$
A_{ij}=p_i q_{ij}/3,\quad b_i=(p_i m/2)^2,\quad
v_i^2=(A_{ij_1},A_{ij_2},A_{ij_3},1-\textstyle\sum_j A_{ij}-b_i,b_i).
$$

Take positive square roots. The weights fit since $p_i\le1$, $q_{ij}\le1/2$ and $0\le m\le1/2$. As in Cycle, reflect about $v_i$, exchange contact slots and negate the odd slot. The two endpoints now need to compare their rates before the flight. The weights are choices of the rule. In particular the work calibration is built into the odd slot.

### What the observers can recover

Each home launches on one contact pointing to its matching partner. Home $j$ counts the signal arriving from $i$ and $i$ counts its own odd outcome. Divide by the total number of releases to obtain $B_{ij}$ and $O_i$. For the reverse experiment use the same prices. At one exchange,

$$
B_{ij}=(1-2A_{ij})^2,\qquad O_i=4A_{ij}b_i,\qquad
A_{ij}=(1-\sqrt{B_{ij}})/2 .
$$

Indeed $A_{ij}\le1/6$. Since $A_{ij}/A_{ji}=p_i/p_j$ and $3(A_{ij}+A_{ji})=p_i p_j$, the measured rates and amounts are

$$
p_i=\sqrt{3 A_{ij}(1+A_{ij}/A_{ji})},\qquad
w=\frac{128}{p_i}\sqrt{\frac{O_i}{4A_{ij}}}.
$$

No other slots, stationary answers, source addresses or offers enter this measurement. The [reader](reader.py) bounds each expression on the input intervals before restricting the price $-64\log(p_i/p_{\max})$ and the payment to integers. Here $p_{\max}=\exp((\sqrt5-3)/32)$. The largest continuous widths were below 0.00456 in rate and 0.684 halves in work. All 120 readings resolved one rate and one payment each on these grids.

## 2a · Observer measurements and effective fields

### The local equation

Let $V$ put the amplitude at each home in its local direction and $S$ exchange the slots as above. Write $a_n=V^* x_n$ for the projection after $n$ exchanges of the packet $x$. Then $a_{n+1}+a_{n-1}=2V^* S V a_n$. Put $P=\mathrm{diag}(p_i)$, let $L$ be the graph Laplacian with conductances $g_{ij}=2q_{ij}/3$ and put $y_n=\sqrt P\,a_n$. Direct substitution gives

$$
2(I-V^*SV)=\sqrt P L\sqrt P +m^2P^2,\qquad
\frac{y_{n+1,i}-2y_{n,i}+y_{n-1,i}}{p_i}=
-\sum_{j\sim i}g_{ij}(y_{n,i}-y_{n,j})-p_i m^2 y_{n,i}.
$$

This is one finite scalar equation on the contact graph. The three terms use the same local rates. The counts at collection include the other slots too. For those the reader uses $x_{n+2}=x_n+2 S V a_{n+1}-2V a_n$. The executable uses the full exchange at every step instead.

On a uniform background, for eigenvalue $\lambda$ of the normalized graph Laplacian, the equation gives

$$
(\epsilon/p)^2=m^2+\lambda,\qquad
\omega/p=2\arcsin(p\sqrt{m^2+\lambda}/2)/p.
$$

Thus the difference has exactly the same gap and slope in local units at every uniform price. The angle per ready rate still changes with price for every positive frequency. This comparison cannot supply an angular proper clock. Neither $\lambda$ nor the exchange count measures a physical momentum or an elapsed time.

### What a deposit changes

For a simple positive mode of fixed $m$ write

$$
M_i=m^2p_i|y_i|^2,\quad T_i=|y_i|^2/p_i,\quad
E_{ij}=g_{ij}|y_i-y_j|^2,\quad
K=\sum_i M_i+\sum_{i<j} E_{ij}=\epsilon^2\sum_i T_i
$$

with the edge sum over contacts. Differentiate the stationary quotient $K/\sum T_i$ at fixed $y$. Its variation through the eigenvector vanishes by the equation. Since $\partial\log q_{ij}/\partial\log p_i=p_j/(p_i+p_j)$,

$$
\frac{\partial\log\epsilon}{\partial\log p_i}
=\frac{M_i+\epsilon^2T_i+\sum_{j\sim i} E_{ij}p_j/(p_i+p_j)}{2K}.
$$

These weights are nonnegative and sum to one. A deposit lowers the local rate. For finite changes the min–max principle applied to the same quotient gives the corresponding monotonicity of the ordered frequencies, including at a crossing. Lowering a rate decreases the numerator and increases the denominator for every fixed trial vector. The effect depends on where a mode has support. This calculation on the law does not assign a force to either deposit.

## 2b · Shared readings

Ten strict repairs leave one spare half and one incident unit of squared writing per home before the source. Keep sixteen additional halves at 0 or move them by actual reserve offers to 13. Include every wait. For each placement compare payments of 0, 8 and 32. The ready rate at 1 stays at 0.94637. Its matched neighbour 0 changes from 0.73703 to 0.94637. Across payments the fraction from 1 to 0 stays between 54.44% and 54.68% with the source at 0 and between 49.11% and 49.32% with it at 13, enclosing the simultaneous intervals.

Each home publishes the counts for every launch, both signs of each local ready question and all recorded offers at the selected recipient. The inferred rates predict the 120 stationary ready fractions and 180 joint fractions on the first shared face in address order. All agree within the stated intervals. On each preparation the final recipient of an independent release spends the inferred extra amount compared with its [baseline](../duet_watch/balance/README.md). The following comparison uses the launch at 5. Each column covers six preparations and twenty receiver addresses.

| Prediction | Misses at 7 | At 23 | At 59 | Inside intervals |
| --- | ---: | ---: | ---: | ---: |
| Two participants and payment | 0 | 0 | 0 | 360 |
| Replace each $q_{ij}$ by $p_i/2$ | 8 | 32 | 68 | 252 |
| Omit the payment term | 49 | 62 | 65 | 184 |

The last column keeps ties. Independent draws within each setting give exact binomial limits with tail $0.01/20000$ each. The 900 proportions used here have simultaneous coverage of at least 99%. The direct neighbour effect uses an explicit comparison. The longer response follows by repeated contact. This leaves open a geometric interpretation, independent moving clocks and a stable massive species.

In a [release funded entirely by the repairs](front/README.md), first arrivals locate the deposit. Counts between unchanged homes predict the work and reveal when an inward current first appears. The early readings also predict fresh personal clock answers at all twenty homes.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). For each setting the execution computes the full distribution once and checks all twenty credits. The 8,388,608 one-exchange and 65,536 later draws per setting use copies without feedback. Each digest covers ordered one-byte slot indices. All homes receive the same books. The uncompressed SHA-256 on Windows and Linux is 64ac2707b221cb5ef5e57c3a01d221f37d25e816df3dd301c06efec62188ff90.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_joint.run 3
python -B -m model.candidate_laws.duet.experiments.duet_joint.check
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_joint
~~~
