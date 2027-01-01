# What three last payments predict across the ring

**2a · Bounded Level 202, seed 1486.** On the [stopped copies](DISCHARGE.md), three neighboring workers can predict counts on the opposite side without buying a sequence of random commands. A positive symmetric matrix gives every three-bit comparison across the remaining path. **The transfer is spatial and has fixed endpoints.** Removing the endpoint condition restores rotation symmetry but breaks positivity.

[Reader](forest.py) · [Stopped bills](stops.json.gz) · [Opening records at 59](shift59.json.gz) and [83](shift83.json.gz) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=last-payments)

## A comparison across the ring

Use the cyclic order 8, 21, 38, 23, 10, 3. Stop on a copy when 8 receives its 24th, 25th, 26th or 27th payment from 19. Check that 23 has received the same count from 40. Hold the sponsors and finish the first discharge. Write R, L or O according as the worker's last payment went to the next worker, the preceding worker or outside. The bit is one for R alone. Each worker already has an issue in its original prefix. If its last such issue went through door $d$ and its first discharge bill has $n$ issues, its final door is $(d+n)\bmod 3$. The reader checks the full rotation and outlet counts.

The 80 openings and four cuts give the following exact counts. In the final column add one unit apiece at 8 and 23 on the same copy and finish the second discharge.

| Bits at 3, 8, 21 | Cases | 38 reads one | 23 reads one | 38 and 10 both read one | 23 then pays 38 |
|---|---:|---:|---:|---:|---:|
| 010 | 34 | 8 | 9 | 2 | 15 |
| 101 | 13 | 5 | 4 | 2 | 8 |

The forecast uses the opening list, the cuts and service rule before reading either bill. It predicts frequencies across the panel. The reader also matches each six-letter record to **all 18** second-bill counts. Both priorities at both paces give the table. They repeat the comparison on reused records. The cuts of one preparation are correlated. These are retrospective checks, with no sampling error or claim of independent trials.

## Why there are exactly 320 possibilities

After discharge every worker is at reserve. If a last payment went to another worker, that recipient had to issue later to finish at reserve. Thus the last directions cannot form a cycle. On this ring they must contain O and cannot have an adjacent RL, including across the closing edge.

Two openings and cuts with identical last directions would have the same final doors. Starting doors are fixed, so their issue-count differences are three times integer rotation differences $d_i$. Write $g$ for opening units by worker plus the supplies at 8 and 23 through the cut. Conservation gives

$$
g_i-g'_i=3d_i-d_{i-1}-d_{i+1}.
$$

The circulant with row $(18,7,3,2,3,7)$ times this difference operator is $40I$. Applying that circulant to each supply and taking residues modulo 40 gives **320 distinct results**. The reader enumerates exactly 320 allowed direction lists. Every one therefore occurs once. Each list fixes the next doors. Starting from reserve, follow those doors on the two new units to predict the later bills, using the [order independence of completed payments](DISCHARGE.md).

## Which comparisons have positive transfer?

For successive bits 00 the later worker can have paid L or O. After a one it cannot have paid L. A one itself always means R. The multiplicities are

$$
T=\begin{pmatrix}2&1\\1&1\end{pmatrix}.
$$

For either conditioning word $a,(1-a),a$ in the table, the remaining bits $l,c,r$ at 38, 23, 10 occur exactly $T_{al}T_{lc}T_{cr}T_{ra}$ times. Both fixed edges have weight one. The word rules out both directed cycles. This predicts every triple. For instance the number with middle bit one is $((T^2)_{a1})^2$, giving 9 and 4. The matrix is symmetric positive definite with determinant one. Reflecting about 23 gives a sum of squares after conditioning on its bit. Both sides have the same endpoint. The two outer readings have positive covariance, respectively $4/34^2$ and $1/13^2$.

The boundary matters. The first two inside positions have unequal frequencies in either row. For the complete ring, the product around the cycle overcounts the all-zero word by one and the all-one word by one, corresponding to all L and all R. The true frequencies are rotation invariant. Yet with the same orientation at each worker, the centered correlation at separation three is $24/320-(88/320)^2=-1/1600$. A positive self-adjoint transfer would require a nonnegative third moment. The measured counts therefore do not supply a stationary positive transfer for this bit. No duration or energy is inferred.

Run `python3 -IBS forest.py` here.
