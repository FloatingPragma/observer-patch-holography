# What entropy does a disjoint group measure?

**Janus Scatter · 2a · Observer measurements.** Keep exactly the [ordered triples](PANELS.md) read by one group on the positive comparison hand. The other group reads different signs from the same complete settlement. Under independent fair opening signs, five receipts on 80 homes leave an average uncertainty of **three sixteenths of a bit** about the complete sign frame. The actual residual uncertainty varies across records. The final law remains open.

## Counting the alternatives

Let $N$ be the number of homes and $m$ the number of edges outside the group. Write $Y$ for the group’s fragment, $X$ for the complete incoming frame at its first receipt and $B$ for the number of alternating paths on the hidden edges that reflect throughout the interior of the fragment. The [inverse](panels.py) shows that the fibre of $Y$ contains exactly $2^B$ possible $X$. Uniform independent openings and the reversible rotation make all $2^{3N}$ frames equiprobable. Thus, in bits,
$$
-\log_2 P(Y)=3N-B,\qquad
H(X\mid Y)=\mathbb E B,\qquad
H(Y)=3N-\mathbb E B .
$$
This score is for the restricted sign readings. Even a complete sign history leaves randomness in the full books.

For three receipts each path tests just one hidden endpoint. The two exterior inputs there must take a particular pair of values for the test to miss the hidden input. All incoming bits on a fixed receipt are independent, including those at different endpoints. Hence $B$ is binomial with $2m$ trials of probability $1/4$. For two receipts $B=2m$. With the fixed positive rotation $B=0$ from three receipts onwards.

## Five receipts

Follow one hidden bit. Its three interior tests take place at $h,j,h$ on successive receipts $t,t+1,t+2$. Start at the complete frame at $t$.

1. At $h$ two fair inputs must give the reflecting pair. This has probability $1/4$.
2. At $j$ the next two exterior inputs come from two other homes’ outputs at $t$. These homes differ from $h$. Their output triples are independent uniform and independent of the first test.
3. At $h$ the last two exterior inputs return from its two exterior neighbours. At each neighbour the outgoing sign on slot $k$ equals the incoming sign on $k-u_k$. Fix the whole triple at $h$ at $t$. This fixes the input $u_k$ sent to that neighbour, and so chooses which of its other two neighbours supplies the returning sign. These two suppliers at distance two are different. Neither was used by the second test. A coincidence would require a triangle or four-cycle. Thus their two outputs at $t$ are again independent fair signs even after conditioning on the earlier tests.

The [chart check](test_information.py) verifies the required separations. Survival has probability $1/64$ for each path. Summing gives $\mathbb E B=2m/64$. This argument needs no independence between surviving paths.

| Homes | Receipts | Mean hidden bits | Entropy of either group | Mutual information |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 3 | 1.5 | 58.5 | 57 |
| 80 | 3 | 3 | 237 | 234 |
| 80 | 5 | 0.1875 | 239.8125 | 239.625 |

The groups together read the whole first frame, so their joint entropy is $3N$ throughout. On the [ordinary releases](alignment.json) the five-receipt residual totals were 103 and 75 bits in 512 releases per group, against 96 expected for each. These are counts from dependent comparisons on one group of bookings.

## What this rules out for a clock

On the ordinary uniform preparation every positive weight in one of these sign tables is an integral power of two. Even if one supplies a density matrix diagonal in this record basis with this spectrum and allows all matrix observables on its support, every modular frequency is a difference of negative natural logarithms of weights, hence an integer multiple of $\ln2$. A pair of nonzero frequencies has rational ratio. Restricting to the classical record algebra leaves only a trivial modular action.

Thus no choice of panel in this matching construction supplies the irrational frequency ratio in the [two-frequency clock implication](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63) from this spectrum. Even the hypothetical matrix action repeats after $2\pi/\ln2$. On a complete sign frame the density is flat and the action is the identity. The result concerns this preparation and these sign records. The full angular comparison records have different weights. Specifying an observable with a different probability is not yet a measurement of phase evolution.
