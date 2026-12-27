# Can arbitrary motion rescue simultaneous collections?

**Janus v1 · 2b.** On 80 homes, any flat spacetime account that puts each collection number at one common time and preserves the neighbour deliveries must allow **at least fourteen** extra forward comparisons. The observers may move independently in any number of spatial dimensions. No choice of radius, bearings, fixed speeds, equal time steps or [least-distorted shape](RANGES.md) is required.

This is a statement about one possible interpretation of the records. OPH supplies no common time. The copy protocol may leave an available signal route unused. A receiver would need an independent signal test to decide whether that route exists. The final law remains open.

[Two-channel reconstruction](README.md) · [Integer certificate](simultaneous.py) · [Previous fixed-direction test](../../DIMENSION.md#can-the-same-directions-give-a-radius-at-every-collection)

## The record and the comparison

Use only the [inferred 80-home chart](results.jsonl) checked on the reserved openings. For collection numbers zero through eleven, starting at each seal, each receiver reads the three neighbouring collections one entry earlier. A dependency across $m$ entries requires contact distance at most $m$. The three earlier replies are outside the claim.

Suppose the events have positions $x_i^k$ at increasing common times $t_k$ in a single unwrapped Minkowski frame. The only required positive readings are

$$
 \|x_i^{k+1}-x_j^k\|\le t_{k+1}-t_k\quad(j\sim i).
$$

Take the signal speed as one. A forward comparison is possible if that inequality with the appropriate time difference holds between its endpoints. This permits null signals. Even the same-home links need not enter the proof.

## Why motion cannot remove all extra comparisons

Let $P$ average the three neighbours and let $J$ have all entries one. Put $\rho=1879/2000$. The [check](simultaneous.py) certifies that both $\rho I\pm(P-J/80)$ are positive definite. It scales them by a positive integer and verifies every leading principal minor by exact elimination. Thus the norm of $P$ on centred inputs is less than $\rho$. Also $\rho<\cos(\pi/9)$ since $8z^3-6z-1$ is increasing above one half, vanishes at $\cos(\pi/9)$ and is negative at $\rho$.

Take any window of $m=9$ or $10$ steps and renumber it from zero. Let $b_k$ be the mean position and $u_k$ the root mean square distance to that mean. Square the positive inequalities and average over the 240 directed contacts. Both ends are uniform over homes. The cross term between the centred positions is bounded by the norm of $P$ times $u_ku_{k+1}$, by Cauchy–Schwarz. Hence

$$
 (t_{k+1}-t_k)^2\ge
 \|b_{k+1}-b_k\|^2+u_k^2+u_{k+1}^2-2\rho u_ku_{k+1}.
$$

Place an auxiliary vector of length $u_k$ at angle $k\pi/m$ in a separate plane. Since $\cos(\pi/m)>\rho$, each time step bounds the length of the step in the combined mean and auxiliary coordinates. Sum and apply the triangle inequality. The auxiliary vectors at the two ends point in opposite directions, so

$$
 (t_m-t_0)^2\ge \|b_m-b_0\|^2+(u_m+u_0)^2 .
$$

For **any** permutation of the homes, the mean squared distance from each initial home to its paired final home is at most that right side, again by Cauchy–Schwarz. At least one of the pairs therefore admits a forward signal.

## Count distinct tests

At lag nine each home has four destinations outside its recorded reach, three at distance ten and one at eleven. The [check](simultaneous.py) partitions these ordered pairs into four disjoint permutations. At lag ten the unique farthest partners give one permutation. Apply the argument once per permutation in each time window.

| Lag | Windows | Permutations per window | Required extra comparisons |
| ---: | ---: | ---: | ---: |
| 9 | 3 | 4 | 12 |
| 10 | 2 | 1 | 2 |

The endpoint pairs differ across permutations, lags and windows. This counts distinct event pairs. It does not specify which member of a permutation admits a signal. At least one must. A chart that preserves every absence as well as every delivery must abandon one of the hypotheses.

## How large a departure from simultaneity would be needed?

Allow each event its own time in the same frame. Let $t_k$ be the mean time, $\sigma_k$ its root mean square spread and $T=t_m-t_0$. Positive neighbour links keep the mean times nondecreasing. Their root mean square time difference is at most $t_{k+1}-t_k+\sigma_k+\sigma_{k+1}$ by the triangle inequality. Preserve the term dropped in the auxiliary-plane step as another coordinate increment $\sqrt{2(\cos(\pi/m)-\rho)u_ku_{k+1}}$. If one entire permutation has no forward signals, the mean distance at its endpoints exceeds $T$. Thus with $\sigma_*=\max_k\sigma_k$,

$$
 (T+2m\sigma_*)^2-T^2 >
 2(\cos(\pi/m)-\rho)
 \left(\sum_{k=0}^{m-1}\sqrt{u_ku_{k+1}}\right)^2 .
$$

This necessary bound refers to the proposed positions and times. It gives no numerical clock spread from the signs alone. A curved description or a route restriction can change the conclusion.

~~~sh
python -B -m model.candidate_laws.janus.fields.transit.simultaneous
~~~
