# Can a home predict the return with whole units?

**Universes · nine-door bench · 1 and 2a.** Give home 0 one positive unit at the first contact. The published [strict transfers](NINE_DOORS.md) can only give it zero or a positive amount two exchanges later. The exact wave predicts $-1/3$. Allow a transfer at a difference of one, with a choice of where to leave the excess. This gives a negative reading in 29 of 81 equally likely cases and the right mean. The signals in individual trials fluctuate.

The choice and wiring below are supplied apparatus. These are deductions and enumerations on the proposed bench, separate from Janus settlement. No candidate receives a grade. The final law remains open.

[Operation](tie_exchange.py) · [Enumeration and controls](test_tie_exchange.py) · [Long-run limit](pulse_return.py) · [Independent check](test_pulse_return.py)

## 1 · One more kind of comparison

Use the [same nine doors](NINE_DOORS.md) on the same three sides. Keep the original strict transfers until all combined amounts differ by at most one. A transfer across a difference of one now exchanges those two combined amounts. It leaves their squared sum unchanged. Use these ties only to place the larger combined amounts first in a local order. Each such exchange reduces the number of inverted pairs, so this also terminates.

Number doors by side in triples. Visit them in order $0,3,6,1,4,7,2,5,8$, starting at one of the nine positions. A ticket specifies that start. Write $2X=9a+r$, $0\le r<9$ for the incoming total $X$. If $x$ is the incoming list, the outgoing list is

$$
y_i=a+1_{\{i\text{ among the first }r\}}-x_i.
$$

This formula checks the individual transfers. The operation preserves the signed total. The same ticket recovers $x$ from $y$, since their totals agree. With a uniform ticket each door has mean $2X/9-x_i$. Thus the [minimum excess in expected squared amount](NINE_DOORS.md#can-a-random-order-remove-the-need-for-smaller-units) is attained for every integer input. At a single unit the fractional part is $2/9$. Nine is therefore the smallest size of an equally likely ticket set giving every door the correct mean in that case.

## 2a · What the receiving home can distinguish

The three side totals alone also follow a reflection in expectation. Each side is visited once per three consecutive doors. Its combined amount is therefore one of the two integers bracketing $2X/3$. The starting side alone suffices for these sums. A uniform choice of starting side attains the minimum possible total variance of the outgoing side sums, zero if $3$ divides $X$ and $2/3$ otherwise. Three equally likely choices are necessary for the indivisible unit in this class.

Route each triple to the neighbour across that side. At home 0 count the sum of the next arrivals after two exchanges on both the 20 and 80 home charts. This counts exchanges on a mounted bench. It supplies no duration. A single positive unit first leaves combined side totals $(1,1,0)$ in a uniformly chosen order. Subtract the original incoming unit on its own side. Each neighbour with a signed unit now sends its negative back with probability $1/3$ and zero otherwise. At zero side input the return total is zero. The first choice and three independent next choices give the full prediction below.

| Total at 0 | $-2$ | $-1$ | $0$ | $1$ |
| --- | ---: | ---: | ---: | ---: |
| With ties, out of 81 | 2 | 27 | 48 | 4 |
| Original, uniform legal destination, out of 8 | 0 | 0 | 6 | 2 |

The first mean is $-1/3$ and the variance is $10/27$. The second mean is $1/4$. The original rule moves the unit to one of the other eight doors at each exchange. At the second exchange two of those doors point back. Its sign cannot change under any legal ordering. At nine units the tie rule returns $-3$ with certainty since the neighbour totals are divisible by three. This suffices for exact side sums only under the balanced tie order. At 27 units both rules return $-9$ because the three neighbour totals are divisible by nine. The 27-unit control would miss the difference at one unit.

### What changes with the number of exchanges?

Let $b_t$ collect all three incoming side amounts at each of $n$ homes. The ideal step $U$ is an orthogonal reflection at each home followed by a permutation. The actual step has the form $b_{t+1}=Ub_t+\epsilon_t$. Each local rounding error before routing is either zero or, up to sign, a coordinate vector minus $(1,1,1)/3$. This gives two distinct guarantees.

* For any tickets, $\|b_t-U^tb_0\|_2\le t\sqrt{2n/3}$ by the triangle inequality. The error in any home total is at most $t\sqrt{2n}$. With a pulse of $k$ units divide the bounds by $k$ to compare with a unit pulse. A fixed finite horizon and tolerance therefore admit a deterministic integer implementation.
* With fresh independent uniform starts at each home the conditional errors have mean zero. Each nonzero block has covariance $(I-\mathbf1\mathbf1^\top/3)/3$ before routing. Thus the mean follows the wave exactly. Cross terms between different exchanges vanish by conditioning on the earlier choices. The propagated error covariance has operator norm at most $t/3$. A detector summing its three arrivals has squared norm three, so the variance of its total is at most $t$. The mean of $m$ independent repetitions in units of the initial pulse has standard error at most $\sqrt{t/m}/k$.

The fluctuations have a cost. In expectation each exchange adds $2/3$ to the sum of squared side amounts per home with an indivisible total. Neither bound promises fixed storage forever.

## Can any finite memory do better forever?

Take one incoming unit at $j$ from $i$. Use a fixed finite set of joint configurations, including all messages and detector memory, fixed transition probabilities and a fixed real mean reading per configuration. Include a finite periodic schedule in the configurations if desired. Compare that predicted mean with the ideal return at $j$. Allow even a central controller. There is a strictly positive minimum long-run root mean square error for every directed choice on either chart.

| Homes | Directed choices | Minimum RMS error in units of the pulse |
| ---: | ---: | ---: |
| 20 | 60 | 0.271570 |
| 80 | 120 | 0.196098 |
| 80 | 60 | 0.200594 |
| 80 | 60 | 0.210379 |

**Why the restriction holds.** Powers of a finite stochastic matrix are bounded. For an eigenvalue on the unit circle choose a component of maximal eigenvector magnitude. Equality in the triangle inequality forces every successor of positive probability to have that magnitude and advance by the eigenvalue's phase. Following successors eventually repeats a state. Thus the eigenvalue is a root of unity. Bounded powers exclude nontrivial Jordan blocks there. All other components decay. The predicted mean approaches a periodic sequence.

Let $P_\lambda$ be the orthogonal projector of the adjacency matrix at eigenvalue $\lambda$, $w=(P_\lambda)_{jj}$, $h=(P_\lambda)_{ji}$ and $c=\lambda/3$. For $|c|<1$ put $\theta=\arccos c$. The [two-step recurrence](NINE_DOORS.md), with values $w,h$ at exchanges zero and minus one in this mode, gives

$$
w\cos(t\theta)+\frac{cw-h}{\sqrt{1-c^2}}\sin(t\theta).
$$

Only $\lambda=3,0,-3$ can be periodic by the algebraic integer argument in the precision bound. The endpoint modes are constant or alternating since adjacent entries of their eigenvectors coincide or have opposite signs. All other modes have zero time-averaged product with any periodic sequence and with each other, by summing geometric series. Therefore the minimum limiting mean square error is exactly

$$
\frac12\sum_{\lambda\notin\{3,0,-3\}}\left(w^2+\frac{(\lambda w-3h)^2}{9-\lambda^2}\right).
$$

A four-state cycle that simply reports the periodic part attains it for the specified input and detector. This is a lower bound for any more restricted apparatus. It concerns a fixed autonomous finite system for unbounded exchanges. It allows arbitrary accuracy for a chosen finite time. Unbounded signed amounts, an external changing source or a different target fall outside the exclusion.

**Checks.** With $p$ the square-free characteristic polynomial of $A$, evaluate the polynomial $p(z)/(z-\lambda)$ at $A$ for each root, then divide by $p'(\lambda)$ to obtain $P_\lambda$. The [exact calculation](pulse_return.py) works modulo the polynomial of the nonperiodic roots and sums over them using Newton sums. The [other calculation](test_pulse_return.py) diagonalizes the real symmetric matrix and collects the projectors, including repeated eigenvalues. The complete bipartite graph with three homes per side gives zero error, as required for a periodic control.

~~~sh
python -B -m model.evaluation.universes.pulse_return
python -B -m pytest -q -W error model/evaluation/universes
~~~
