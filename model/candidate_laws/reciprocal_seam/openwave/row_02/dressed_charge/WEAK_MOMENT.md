# Can A read a spin-half response with charge probes alone?

**Yes, on returning to the measured angular line.** A interchanges two charge probes and interferes the two orders. Perpendicular probes give 155,585 dark and zero bright returns in the simulated bank. Omitting the middle line selection changes the bright fraction to 95.0%. The spin-half relation holds across all five degenerate copies, including the ones the preparation leaves empty.

[Observer counters](weak_moment.py) · [Full-word comparison](test_weak_moment.py) · [Exact operator identities](test_weak_moment_exact.py)

## What A measures

Prepare [the charged line from zero exchange energy](WEAK_ZERO.md) with the intermediate singlet at A 1553752664. The other observers Z 1553752996, B 1553752667 and H 1553752688 keep their reciprocal readings. Use replicas of opening 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The price read from the blank is 3.41848 to 3.41943 neutral exchange units after field subtraction. Park the exterior, faces and other services. The experiment supplies the coherent paths, address control, charge phase and comparisons below. These are new simulations.

1. Choose one of the thirty internal edges coherently with uniform amplitude. For edge $ij$ with $i<j$, compare swapping the two complete labels and applying the charge phase $D_i=1-2n_i$ in opposite orders. Here $n_i$ is one for **both** L and D and zero otherwise. At full gain the exposure $\pi$ of $(I-S_{ij})/2$ gives the swap $S_{ij}$.
2. Keep the difference output $(S_{ij}D_i-D_i S_{ij})/2=(n_i-n_j)S_{ij}$. Recombine the address onto the unit row $w_{ij}/\sqrt8$ where $w_{ij}=x\cdot(v_i\times v_j)$. Use the unit slow bearings $v_i$ of the [two charts](ORBITAL_BALANCE.md). The sum of squared weights is 8 for every unit $x$ by rotational symmetry and $\sum_{ij}|v_i\times v_j|^2=24$.
3. Keep the [lowest price in the four-dimensional rotation type](WEAK_ANGULAR.md), denoting this flag by $P$. Accept every weak outcome. Repeat with the second direction. Compare the two orders coherently, with identical success flags. At the end read bright or dark and weak doublet or quartet. All other outcomes count as refusals.

The basis for $x$ uses pole 10. The oblique probe uses pole 0. Subtract the projection on $x$ from that bearing and normalize to get $y$. No spin phase, angular sign bin or auxiliary neutral angular reference enters a probe.

## Why projection matters

Write $J_x=\tfrac i2\sum_{ij} w_{ij}(n_i-n_j)S_{ij}$. The retained amplitude is $-iP J_x P/\sqrt{60}$. To compute it, write $p$ for a four-dimensional lower-line amplitude on unordered pairs. Its twelve row sums vanish. With U at $i$, L at $j,k$ and doubles on $D$, put
$$
 a=2p_{jk}-p_{ij}-p_{ik},\qquad
 b=\sum_{d\in D}(2p_{di}-p_{dj}-p_{dk}).
$$
Take the five lifts of $p$ in this order,
$$
 a,\quad 9b-5a,\quad
 p_{ij}+p_{ik}+p_{jk},\quad
 \sum_{d\in D}(p_{di}+p_{dj}+p_{dk}),\quad
 \sum_{\{d,e\}\subset D}p_{de}.
$$
The first two are weak doublets since the sum over the three choices of minority vanishes. The other three are symmetric quartets. The minimum forces the all-pair price 22 and hence a lift from a pair function. There are nine possible unordered label pairs, excluding U,U. Each label supplies a zero relation by summing the pair rows at its positions. The four relations and these five coefficient patterns have rank nine. The Gram matrix is positive definite, so the five copies exhaust $P$.

Let $T$ assemble the five lifts. The [integer check](test_weak_moment_exact.py) sums over all 83,160 words. It gives $T^\dagger T/126=G\otimes I$ and
$$
 T^\dagger n_i T/126=(7G-2B)\otimes I/12+B\otimes Q\chi_i Q
$$
on the zero-row pair space. Here $Q$ projects onto that space and $\chi_i$ marks pairs containing $i$. The calculation uses the orbits fixing one port, classified by both pairs' membership of that port and their intersection size. The scalar term disappears on taking the commutator with a swap because $T$ intertwines every permutation. With $G=LL^T$ and $M=L^{-1}B L^{-T}$, the eigenvalues of $44M$ are $-26,-11,-5,10,25$. A meter that counts only L would instead read a rank-one matrix on the two doublets.

Multiplying in the unordered pair space gives
$$
 PJ_xP=g_r M\otimes O_x,\qquad
 g_r=(10+7r\sqrt2-2r\sqrt5+7\sqrt{10})/60.
$$
Here $r=1$ for the slow chart and $-1$ for the fast one. The second factor is the sign of a fifth turn with positive bins $(1,3)$ or $(1,2)$ respectively. The exact test clears the radicals in the projections and checks the equality at all twelve poles of each chart. Those span the directions. Within one chart $O_x O_y=(x\cdot y)I+i O_{x\times y}$. Across charts the signs commute. These identities are checked on the actual rotation words.

Thus for either chart the two orders have the same success probability, independent of angle. For an incoming vector $\psi$ on the line it is $g_r^4\|(M^2\otimes I)\psi\|^2/3600$, strictly positive. Conditional on success, the bright probability is $(x\cdot y)^2$ for every input, including a subsystem of a larger preparation. For a slow and a fast probe the two orders agree. On the prepared source, 37.99% of the two slow probe returns are quartets. Dropping those words inside the calculation would change the result for the rate.

Two directions separated by an angle $\theta$ implement a spin rotation of $2\theta$ in the selected angular factor relative to repeating the first direction. Both paths apply the same filter $M^2$ to the copies. Three successive pairs at $\theta=\pi/3$ give minus relative to three repeated-direction pairs. Six pairs give plus. These last two statements are operator comparisons, with no simulation of rare long sequences. The [whole-port turns](WEAK_TURN.md) act on both angular factors and give plus in the commuting half-turn experiment. A scalar response commuting on this probe menu fails. The experiment does not identify a unique spacetime spin, exchange statistics or lepton family.

## Counts and controls

| Settings | Returns | Bright fraction | 99% simultaneous radius |
|---|---:|---:|---:|
| Perpendicular | 155,585 | 0 | .00531 |
| Parallel | 155,928 | 1 | .00531 |
| Oblique | 156,266 | .20145 | .00530 |
| Two charts | 78,740 | 1 | .00747 |
| Order copied | 156,253 | .49767 | .00530 |
| Middle selection absent | 1,018,364 | .95015 | .00208 |
| Half probe gain | 38,821 | 0 | .01063 |
| Probe exchange parked | 0 | undefined | — |

Seed 79044661258020 draws aggregate binomial and multinomial counters with $2^{50}$ prepared blanks per setting. The source succeeds with probability .00005859135. Each bank retains its source count and five final counts in order of bright doublet, bright quartet, dark doublet, dark quartet and refusal. Source failures equal the trial total less the source count. For $n>0$ returns the bright frequency has Hoeffding radius $\sqrt{\log(64/.01)/(2n)}+10^{-9}$, including a numerical allowance. The union bound covers all settings. The unfiltered calculation propagates through the full words up to the final flag. An unread copy of the order removes the interference term. At unchanged pulse duration, replacing each internal gain by $h$ in the probes multiplies the success probability by $\sin^4(\pi h/2)$. The preparation and selection calibrations stay fixed.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_moment
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_moment*.py
~~~
