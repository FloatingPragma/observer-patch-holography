# Do the signs distinguish local gain from the history of nearby loops?

**2a.** Yes for the two specified alternatives on the [829 returns](README.md). Given the same measured contacts and pulses, the later sign forecasts lose accuracy when either contribution to the return link is removed. This follow-up reuses the very same outcomes. There are no new preparations or independent replications.

[Plan](SOURCE_PLAN.md) · [Reader](source.py) · [Components](source.json) · [Scores by start](split.json) · [Checks](test_source.py)

| Retained change in the return link | Native log advantage, 829 signs | No like meeting, 294 signs |
|---|---:|---:|
| Direct gain only | 14.192 | 6.488 |
| Ring force history only | 8.695 | 1.571 |

Both pooled scores clear the nominal $\log 200=5.298$ threshold for this pair. The descriptive subset does not separately resolve the gain when the ring force is kept. Neither pooled advantage is uniform. Each control wins on two starts. For instance, the ordinary L3 start containing the 397 fork gives −0.130 against retaining the force alone. The fork itself is outside the 75-write sign sample.

## A factorization on a fixed history

Consider the first two-leg reversal $A\to B\to A$ in the selected movement list. It leaves on active write $a$ and returns on $b>a$. Denote by $U_t$ the link from the **lower** home on this edge to the higher home just before contacts on $t$. In the [calibrated update](../../unison_loom/connection.py), $E_0=0$ and

$$
 E_t=E_{t-1}+g_tY-hF_t,\qquad U_{t+1}=U_t\exp(hE_t).
$$

Here $g_t$ is the lower home's gain from the two contact words, $F_t$ is the right gradient evaluated on the full set of links at $t$, $h=1/3$ and

$$
 Y=i\,\operatorname{diag}(1/3,1/3,1/3,-1/2,-1/2).
$$

The opening link, pulses, free turn and electric drifts preserve the triplet and doublet. Ring products, adjoints, sums and common trace subtraction preserve the split too. Hence $Y$ commutes with every term of the update. For this fixed history write $H_t=-h\sum_{k\le t} F_k$. Each drift factors as

$$
 \exp(h E_t)=\exp\left(hY\sum_{k\le t}g_k\right)\exp(hH_t).
$$

Only the first factors commute through the full ordered product by this argument. Keep the order of the second factors. From $U_a$ to $U_b$ the central gain factors multiply to a single exponential. Use the returning orientation from $B$ to $A$ and call its two link matrices $R_a,R_b$. Reversal of the canonical orientation takes the adjoint and negates the central exponent. Equivalently use the **gain of B** on every contact of that edge. In both orientations the gain factor is

$$
 C=\exp(hKY),\qquad K=\sum_{k=1}^{b-1}\big[b-\max(a,k)\big]g^B_k.
$$

Gains before $a$ contribute for all $b-a$ increments. The gain on $b$ is too late. The [reader](source.py) obtains $K$ twice, by weighting B's gain and by summing the successive cumulative losses of A. Across all 829 comparisons, 794 integers are nonzero and $|K|\le9$.

## Two conditional forecasts

The native return uses $R_b$. Keep the outbound link, every other link, all pulses, elapsed turns and actual final detector unchanged.

* **Gain only** uses $C R_a$. This drops the ordered ring-force drift between the crossings. The link $R_a$ already includes its entire prior history.
* **Force only** uses $C^\dagger R_b$. This removes just the explicit central gain factor accrued between crossings. Every ring gradient retains its dependence on earlier gains, including gains on other edges. That gradient can itself have a central component.

These formulas require no choice of a matrix logarithm. They hold for either crossing orientation because $C$ is central within the block-preserving algebra. The factorization applies to the calibrated reader for a **fixed** sequence of gradients and measured contacts. Recomputing the whole law with different kicks would generally change the gradient history, settings and routes. The two controls are local changes to a prediction. They are neither independent changes of the physical source nor a separation of Abelian and non-Abelian forces.

For a column $v$ the extra factor $C$ can be pushed to the end of transport. Up to common phase it multiplies the triplet by $\exp(5iK/18)$. The two forecasts therefore differ from their respective baseline projections only through the relative phase in a coherent sign reading. If the detector dephased the two blocks, each such phase would be invisible. In particular the force-only prediction and the native one would coincide after dephasing. The first reader keeps both phases at preparation. The second uses the relative phase at the detector. The [prefix test](test_source.py) inserts the replacement literally at the returning crossing. When $K=0$, gain only must match inverse return and force only must match native. That check passes for all 35 zero cases.

## Interpretation and replay

Use the [same probability padding and conditional error assumptions](README.md#error-and-selection-checks). Maximum reader discrepancy is below $3.68\times10^{-9}$. The two comparisons are retrospective. The numerical advantages also exceed $\log 800$ if the eight stated pooled contrasts are counted together. That adjustment cannot compensate for exploratory choices or earlier use of these archives. A successful sign forecast here does not establish free motion, angular range or a spacetime interpretation of the link.

Rows in [source.json](source.json) follow the two-leg rows of [receipts.json](receipts.json) in the same order within each start. They give origin, signed $K$, positive probabilities for gain only and force only, and maximum reader discrepancy. From the repository root the first command checks the compact records. The last one verifies their provenance against the complete archives used in the [main replay](README.md#reproduce-from-delivered-records).

```sh
p=model.candidate_laws.unison_thread.route_hand
d=model/candidate_laws/unison_thread/route_hand
python -m "$p.source" | cmp - "$d/split.json"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.source" ../runs | cmp - "$d/source.json"
```
