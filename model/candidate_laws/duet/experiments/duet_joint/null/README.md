# Weighing by cancelling a local change

The balance uses the [Joint instrument](../README.md). Detecting its beat shift is conditional on the supplied Born rule and hand updates.

**Home 5 recovered payments of 7, 32 and 20 halves by comparing the direction of a beat shift.** Four additional halves reached home 13. A turn on the contacts raised the lowest beat. Which effect won gave one bit about the payment at a time. Five comparisons per preparation resolved every withdrawal.

[Plan](PLAN.md) · [Run](run.py) · [Reader](read.py) · [Reports](balance.gz) · [Checks](test_balance.py)

The law is [Duet Joint](../README.md) at level 0. The final law remains open. This test connects the deposited source, the response to a turn and the work the packet can deliver. The calculation uses an ordinary weighted contact graph throughout. It gives no independent evidence of gravity.

## 1 · Substrate

Use a complete matching of doubles and vacancies, initially blank edges, the prescribed hand directions and six reserve halves at each home before funding. Use the [funded opening](../../duet_watch/balance/PLAN.md) for the packet. Strict repair leaves one spare half and one incident unit of squared writing per home after debit. Include every wait. In the changed preparation give the matching partner of 0 four more halves initially. They reach 0 through strict repair. Transfer each to 13 by successful offers along the contact path.

Each home has the same upper hand after its comparisons, up to phase. During the two releases the base ready rate is $p=\exp((\sqrt5-4)/32)$. Only 13 has a different rate in the changed release, $rp$ with $r=\exp(-1/16)$. The extra reserve remains there throughout the measurement. The terminal collection checks all twenty possible credits. The source position and the four accepted transfers are supplied. The receiver uses neither the prior funding nor the final offers. The common rate enters the error bound for this apparatus and cancels from the balance condition.

## 2a · Observer measurements and effective fields

### A threshold independent of the common clock rate

Write $m=w/64$ for a payment of $w$ halves. Let $R$ be diagonal, one everywhere except at 13 where it is $r$. Set $h=2r/(1+r)$. Give the three edges incident to 13 conductance $h/3$ and every other edge $1/3$. With the [ring turns](../current/README.md) of magnitude $a$, define

$$
(L_a z)_i=\sum_{j\sim i}g_{ij}(z_i-e^{\mathrm{i}a_{ij}}z_j).
$$

The [projected equation](../README.md#the-local-equation) gives the squared difference frequency divided by $p^2$ as an eigenvalue of

$$
H_a=\sqrt R L_a\sqrt R+m^2R^2.
$$

Before the deposit and at zero turn the lowest value is $m^2$. Write $j=13$. Comparing to this fixed reference gives

$$
R^{-1/2}(H_a-m^2I)R^{-1/2}
=L_a-m^2(r^{-1}-r)e_j e_j^* .
$$

For $0<a\le0.08$ the Laplacian is positive definite. A zero of its quadratic form would agree across every edge after transport. A five-edge loop gives a nontrivial phase and the graph is connected, forcing zero everywhere. Conjugate the last display by $L_a^{-1/2}$. The sign of its least eigenvalue is the sign of $1-m^2(r^{-1}-r)(L_a^{-1})_{jj}$. Both changes of variables preserve the numbers of positive, negative and zero directions.

Consequently the changed lowest beat is lower precisely when

$$
w > w_*(a)=\frac{64}{\sqrt{(r^{-1}-r)(L_a^{-1})_{jj}}}.
$$

The comparison uses only the ordering of the two angles on the same branch. The common rate cancels. No linear conversion of clock frequencies across backgrounds enters. The [reader](read.py) chooses a turn to put the threshold between consecutive integers. An independent complex interval inverse verifies each cut to within 0.00001 half of the intended midpoint. No monotonicity of the threshold in the turn is needed.

### Why the receiver can resolve that beat

Use the [fixed detector](../release/README.md) at 5. Multiply each launched contact by $e^{\mathrm{i}a_{ij}/2}$ and undo this before collection. The resulting unit vector $G$ is even under the exchange $S$. The receiver counts returns to the even slot of 5. The following bound on the other modes holds for every $0\le w\le32$ and every registered turn.

Put $Z=19+1/r$, $f_i=1/\sqrt{Z R_{ii}}$, $T=1/4$ and $s=4\sin^2(0.04)/3$. The Rayleigh quotient on $f$ is at most $m^2+s$ since all conductances are at most $1/3$. The second eigenvalue exceeds this bound by at least

$$
D=rh(1-\sqrt5/3-4\sin(0.04)/3)-s-T(1-r^2)>0.151.
$$

Indeed the two turned entries per row perturb the [unweighted gap](../../duet_cycle/DRAIN.md) by at most $4\sin(0.04)/3$ in operator norm. The quadratic form after changing conductances is at least $h$ times the uniform form. The eigenvalues of $\sqrt R L_a\sqrt R$ are those of $\sqrt{L_a}R\sqrt{L_a}\ge r L_a$. Finally the added diagonal is at least $m^2r^2 I$.

Let $k^2=4\sin^2(a/2)/3$. The residual about $m^2+k^2$ vanishes except at 13 and its two turned neighbours. At 13 both turned contacts change weight. At each of the two neighbours just one changes. Thus

$$
\|(H_a-(m^2+k^2)I)f\|^2
\le\frac{[(1-rh)s+T(1-r^2)]^2/r+2(1-h)^2s/3}{20}.
$$

The right side is below $0.00684^2$. The component outside the lowest eigenvector has norm at most $0.00684/D$. Aligning the phase of the lowest unit vector $u$ then gives $\|u-f\|<0.046$.

Write $\Pi=(I+S)/2$ and let $V$ put each home in its direction of reflection. The contact entries of $\sqrt{20}\,\Pi V f$ have the phases of $G$. Their magnitudes are $c p\sqrt{3g_{ij}}\cos(a_{ij}/2)/\sqrt6$ with $c=\sqrt{20/Z}$. The odd entries vanish. The even entry at $i$ is

$$
\frac c{\sqrt{R_{ii}}}
\sqrt{1-p^2R_{ii}\sum_{j\sim i}g_{ij}/2-p^2m^2R_{ii}^2/4}.
$$

Bounding each against the corresponding entry of $\sqrt{20}\,G$ gives $\|\Pi V f-G\|<0.067$. The [interval checks](test_balance.py) include the unchanged preparation, whose uniform trial vector is exact. The norm squared of $\Pi V u$ is at least $1-(T+s)/4$. As in the [return proof](../release/README.md#why-the-lowest-beat-is-visible), the probability differs from $\cos^2(n\omega)$ for the lowest angle $\omega$ by at most

$$
4(0.067+0.046)^2/(1-(T+s)/4)<0.055.
$$

The same eigenvalue bound puts $\omega$ in $[0,\pi/2]$. At zero frequency the corresponding even component stays fixed.

## 2b · Shared readings

Use 131,072 independent detector draws per stop on copies of the preparation. Home 5 keeps 41 counts for each setting. The exact binomial intervals use tail $0.01/2000$ on each side, enlarged by 0.055. Intersect all angular branches. At most six decisions plus the baseline on each of three preparations give at most 861 proportions. The probability of any missed interval is below 1% even when the next turn depends on earlier counts, since each conditional draw uses a fresh stream of trials.

Start with every integer from 0 to 32. For each cut keep the upper group if the changed beat is lower and the lower group if higher. Stop with a tie on overlapping intervals. In the table **down** means the changed beat was lower.

| Cuts in halves | Shifts at home 5 | Surviving payment | Additional offers at collection |
| --- | --- | ---: | ---: |
| 16.5, 8.5, 4.5, 6.5, 7.5 | up, up, down, down, up | 7 | 7 |
| 16.5, 24.5, 28.5, 30.5, 31.5 | down, down, down, down, down | 32 | 32 |
| 16.5, 24.5, 20.5, 18.5, 19.5 | down, up, up, down, down | 20 | 20 |

The independent projected calculation checks all 738 return counts. With the funding revealed, compare four predictions for the fifteen changed beats.

| Assumed change | Missed angular intervals | Wrong directions |
| --- | ---: | ---: |
| Four extra halves at 13 | 0 | 0 |
| Ignore the deposit | 15 | 10 |
| Apply the full slowing everywhere | 15 | 5 |
| Spread the log change evenly | 10 | 1 |

The last comparison was added in the audit. It remains consistent in all five intervals for the lightest payment. The other fourteen correct directions show why direction alone would be a weak test of the source distribution. This detector compares complete preparations with the same supplied stop protocol. It does not measure a spatial acceleration, the cost of operating the controller, or a mass for either of the original cancelling signs.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). It executes the full exchange through stop 32778 and draws histograms from the terminal slot probabilities. Windows and Linux gave uncompressed SHA-256 531d82b8221936727a59552b48accf5daf8fc587ee200916643d6e05b4ca4fe2.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_joint.null.run 3
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_joint/null
~~~
