# Would three rest phases move a localized charge?

Six observers check a prediction of the [two-circuit interpretation](README.md) without counting any analyser port. Prepare a lower at one of the three source addresses and let the field run. If the three cycle tags are persistent phase lines and two acquire a relative half turn, the lower must leave its launch address with probability **8/9**. The third phase can have any value. Repeat the comparison after delivery to the other three addresses.

On these preparations the released face step gives **zero** transfer. It follows at one field record that all three matched return amplitudes agree. This includes complex dynamics of the field. The result tests the proposed identity of the three tags as independently ticking energies on this release. It leaves open other preparations, a different evolution of matter and any energy inference outside that clock comparison.

[Native replay](passive.mjs) · [Readings and controls](passive.json) · [Finite inequalities](Passive.lean)

## What the receivers can compare

Use the signed [tour records](tours.json) from Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The addresses are offsets from the release base in that receipt. The archive fixes the contacts. The initial stocks, field opening and the coherent comparisons are prepared on fresh copies. The three localized inputs are the three full words of the same cycle, including their different electric readings. Each has a single lower in the six-address cut. Place the compensating colours and neutral sibling as in the tours. After delivery use the corresponding three full words at the receiving end.

Keep the two elementary faces 4096602096 and 4096602337 active on the eleven enrolled links of this aperture. Set the initial magnetic readings to zero. There are no transport, selection or reset operations during the wait. Each participant counts its own field records with the [declared schedule](../../../SPEC.md#declared-construction). At equal counts the two ends of the common link compare opposite increments. On separate localized copies the observers sum the outward readings at each owner of the six-address cut. The one reporting $-3$ thirds of $e$ records the lower.

| Register | Launch address | Common link at counts 0, 1, 2, 3 | Holder at every count | Holder after booked cycle on a restored copy |
|---|---:|---|---:|---:|
| Source | 1365534112 | −3, −4/3, 19/27, 371/243 | 1365534112 | 1365534656 |
| Source | 1365534656 | 0, 2/3, 40/27, 440/243 | 1365534656 | 1365534032 |
| Source | 1365534032 | 0, 0, 0, 0 | 1365534032 | 1365534112 |
| Receiver | 1365534480 | 0, 1, 20/9, 220/81 | 1365534480 | 1365534560 |
| Receiver | 1365534560 | 0, 1/3, 20/27, 220/243 | 1365534560 | 1365534160 |
| Receiver | 1365534160 | 0, −1/3, −20/27, −220/243 | 1365534160 | 1365534480 |

The common link runs from 1365534112 to 1365534480. These flux readings are sharp Collider replays. The interpretation of a coherent experiment uses the declared quantization separately. The count of transfers is fixed structurally. The free update acts on the field alone. Its circulation increments have zero divergence since every face closes. Consequently every retained local charge is unchanged at every count. In the quantized step the same divergence commutes with both field factors. Adding further closed faces can change the link readings while preserving this statement. A separate test of each ordinary repair on each of the six launches gives 66 quiet columns with amplitude $+1$. In contrast, the booked cycle moves the lower on all six trials and matches the predicted stocks and flux.

## The finite test

Number positions $j=0,1,2$ within either register. Write $|j\rangle$ for the full launch there. Use the *same* waiting operation on every input. Choose three orthogonal matched outputs, one per holder, with the same cycle convention. Their field reference may differ from the opening. It must be fixed independently of the tag. In a coherent comparison let $W_{ij}$ be the amplitude from input $j$ to matched output $i$. Keep all losses in the denominator. Count $P$ by choosing a localized launch uniformly and asking whether the lower arrived at a different address in that register, whether or not its field matched. Then

$$
P\ \geq\ \frac13\sum_{i\ne j}|W_{ij}|^2
\ \geq\ \frac19\sum_{k<l}|a_k-a_l|^2 ,
$$

where $a_k$ is the complex return amplitude to the corresponding tag. A matched Ramsey comparison reads its real and imaginary parts relative to the same blank. The bound allows leakage, variable field histories and unequal launch costs. It requires no real-matrix or time-reversal assumption.

Indeed, let $\omega=\exp(2\pi i/3)$ and launch $3^{-1/2}\sum_j\omega^{-jk}|j\rangle$. With indices modulo three put
$$
d=\tfrac13\sum_j W_{jj},\quad
x=\tfrac13\sum_j W_{j+1,j},\quad
y=\tfrac13\sum_j W_{j-1,j}.
$$
Then $a_k=d+\omega^k x+\omega^{-k}y$. The last expression in the bound equals $|x|^2+|y|^2$ by the three-point Fourier identity. The squared modulus of each mean is bounded by the mean squared modulus. [Lean](Passive.lean) checks this expansion and bound in both quadratures.

If each tag returns with certainty, the matched matrix is diagonal in the tag basis with entries $a_k$ of unit modulus. Transforming back gives the same amplitudes on each cyclic diagonal, saturating both inequalities. Thus $P=1-|a_0+a_1+a_2|^2/9$. Opposite phases cancel and the remaining modulus is one. The half-turn prediction is conditional. No count realizing a half turn is assumed in the replay.

At zero transfer the stronger conclusion $a_0=a_1=a_2$ follows at **each** count. If the tags persist, there is no relative phase on this clock, modulo whole turns. If they leak, their common matched amplitude alone does not establish persistence. Equating the phase increments to rest energy requires a separate common action and clock calibration. [Clock aliasing](registration/README.md#can-whole-turns-hide-the-difference) addresses whole turns.

## Controls capable of failing

The replay compares the exact formulas with direct sums of the complex amplitudes to absolute tolerance $10^{-12}$. The booked cycle has three different phases and gives transfer one. A supplied sign at just one **position** leaves all three return amplitudes equal to $1/3$ with zero transfer. Swapping two positions gives transfer $2/3$ against a bound $2/9$, testing the strict inequality when the tags mix.

As a positive control read the cycle tag coherently, apply the phases $(1,-1,1)$ or $(1,-1,i)$ and undo the tag comparison. Both give transfer $8/9$. The second splits the conjugate responses with a complex operation. These are calculated predictions with supplied phase controls. They establish the sensitivity of the proposed transfer reader. They supply no released phase or internal rest energy.

## Reproduce

From the research root, first use the [tour instructions](README.md#reproduce-from-the-rer-root) to recheck the original source against the archive if desired. The small replay requires the sibling Collider checkout and Node 22 or newer.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_11/echo
node "$d/passive.mjs" "$d/tours.json" ../large-defect-collider | cmp - "$d/passive.json"
proof="$PWD/$d/Passive.lean"
(cd Lean && lake env lean -DwarningAsError=true "$proof")
~~~
