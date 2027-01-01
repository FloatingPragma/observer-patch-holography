# How much of Y's survey follows from X's?

**2a and 2b · [Exact bounds and readings](weights.py) · [Two placements](README.md) · [Earlier fourteen phases](../../../experiments/tidal_shape/reply_area/three/TRANSFER.md#which-weights-are-justified)**

X and Y observe the same list of complete 865-entry cycles. At each centre, mark a contact if either endpoint last paid the other. Sum the numbers of times both contacts are marked over the three unordered contact pairs. Call this count, averaged per cycle, $P_X$ or $P_Y$. On the two registered placements we find

$$
\boxed{P_Y=3P_X-1685}.
$$

This prediction needs a particular comparison at **both** centres. Pool the cycles with any common nonnegative weights summing to one. Keep all 865 positions equally weighted within each cycle. Given the three neighbour door numbers at a centre, every available payee must be equally frequent there. A neighbour pointing in is unavailable since mutual last issues are excluded. A triple of zero weight imposes no condition. This is saturation of the [conditional entropy bound](../../../experiments/tidal_shape/reply_area/four/turns/ENTROPY.md). Computing entropy separately for each cycle and averaging would answer a different question.

**Reading the native records.** Use the first cycle of each of the 126 [preparations](README.md#native-check-and-shorter-windows) with equal weights. Both observers meet the conditional frequency test. On each placement the measured $P_X=5893/7$ predicts $P_Y=5884/7$, which Y records. Each observer records an average of 141 triple incidences. These are exact counts on a controlled list. Testing uniformity at Y already reveals the neighbour frequencies that fix its pair sum. This is a consistency relation. A [separate test](EXTERIOR.md) uses only records outside both surveys.

## The freedom left after the frequency test

In a single cycle at a given centre let $B$ count positions with exactly two contacts marked and $T$ those with all three. Use the same symbols for weighted means. Then $P=B+3T$. The number of marked contacts is one plus the number of neighbours pointing in. A centre with one, two or three marks has respectively three, two or one available payees. At saturation its conditional entropy therefore satisfies

$$
865 H=(865-B-T)\ln 3+B\ln 2.
$$

Allow mixtures of **all 126** cycles, including different starting classes for the long drive. Simultaneous saturation implies $T_X=T_Y=141$ and $3B_X-B_Y=839$. Hence the boxed relation and

$$
H_Y-H_X=(P_X-P_Y)\frac{\ln(3/2)}{865}.
$$

| Placement | Possible $P_X-P_Y$ at saturation | What follows |
|---|---:|---|
| Level 2 | $9/7$ | Both pair sums are fixed. |
| Bounded Level 202 | Full closed interval $[1,5/3]$ | Y always has higher entropy. Measuring one pair sum fixes the other. |

On bounded 202 the endpoint mixtures have $(P_X,P_Y)=(842,841)$ and $(2525/3,840)$. In particular saturation alone does not select the full work comparison of the two original surveys. If X also matches its work prediction, Y must match its own. The [work surface calculation](../../../experiments/tidal_shape/reply_area/three/SURFACE.md) uses the pair sums divided by 865 and the triple count divided by 865. Identification with proper area or a gravitational response remains open.

The earlier rank-13 conclusion for fourteen phases in **one** long cycle is consistent with these results. Its uniform choice gives the point $9/7$ here. The two endpoints use mixtures across starting classes. The interval describes a freedom in selecting the records, with the law and the local instrument held fixed. It does not explain how a physical history selects them.

## Exact certificate

List cycles by the lexicographically first twelve-door pattern on each, with positions in chart order. A row below has one entry for each of the 126 cycles. Begin with an all-ones row and then, at X followed by Y, take the allowed neighbour triples in lexicographic order. In the registered neighbour order, subtract the count of the first available payee from the count of each other available payee. These 56 difference rows must have expectation zero.

The matrix including normalization has rational rank 16 on Level 2 and 15 on bounded 202. Appending the two triple rows and $3B_X-B_Y$ leaves both ranks unchanged. Their expectations are thus fixed, with the equal-weight list supplying their values. Appending both individual $B$ rows gives rank 16 on both placements.

For bounded 202 write $D=B_X-B_Y$ as a row. For each endpoint the replay supplies nonnegative cycle multiplicities satisfying every difference equation and giving the claimed value. It also supplies a linear combination of the 57 rows bounded componentwise by $D$ at the lower end and by $-D$ at the upper. The coefficients on the all-ones row are $1$ and $-5/3$ respectively. Taking expectations proves both bounds. Mixing the endpoint lists attains every intervening value. The two lists have 60 and 18 cycles with repetitions. Run `python3 -IBS weights.py` to check the certificates and print the preparations with their multiplicities.
