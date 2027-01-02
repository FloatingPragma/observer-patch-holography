# Seven answers to learn the phase

**2a · Observer measurement · PC-005056.** At P, use each incoming payment from H as a local clock tick. In each complete intake, did S pay P? Score one for yes and zero for no. Given the repeating pattern read from the archive, use the first seven answers to determine its phase and predict the next 57. A four-state autonomous classical machine has probability at most **1/1296** of matching that continuation, even with an arbitrary starting distribution after the first seven. On the same trials, four states suffice for the analogous answers about F.

[Four-state theorem](README.md) · [Exact replay](records.py) · [Two-return preparation](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/README.md) · [Original books](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/books.json.gz)

## What P measures

Use level-indexed repair v0.1 on the two bounded Level 202 placements. Keep the original opening. Compare free service and the two separate grants of two units to F or Y at H contact 16. Read P's receipts in each intake ending in its three ordered issues. The replay checks one H payment per intake through contact 88, then one or zero payments from each tested branch in the scored intakes.

| P | H | S | F | Repeated S block, contacts 25–88 | Repeated F blocks, free / grant to F / grant to Y |
|---|---|---|---|---|---|
| 662994 | 662999 | 662829 | 663005 | 10010100 | 1110 / 1101 / 0111 |
| 1728332 | 1728345 | 1728335 | 1727667 | 01001010 | 0111 / 1110 / 1011 |

Our first prediction that `010100` would start at contacts $27+8k$ on both placements failed at the second. There `0100101` starts at $25+8k$. The earlier experiment already reported a phase change. This is a reanalysis of the archive. Both displayed S blocks have $D=5$, and both complete S words have $D=8$. All six F words have $D=4$. The phase grant took place before the window. Cycling through four positions with the appropriate output labels is the positive control.

For disjoint factors multiply their probability ceilings. Given a successful past of positive probability the machine has some distribution on its four states at the next factor. The bound holds for every distribution. This requires no independence. Thus the probability of either specified 64-bit S record is at most $(4/11)^8$. Below we strengthen the test that lets P learn the phase.

## A stronger estimate on one block

The later [sharp bound](sharp/README.md) of $1024/3125$ improves the $1/3$ argument below on this block of complexity six.

Use the notation and first-difference inequality (1) of the [proof](README.md#who-owns-each-suffix). The first-difference test alone leaves no assignment on `010100100` or `0100100101` if success exceeds $1/4$. Indeed a state assigned two incompatible suffixes $i<j$ differing before offset $j-i$ could achieve at most $1/4$ on the earlier one. For the first word take positions 0, 1, 5, 6, 7. For the second take 0, 1, 2, 6, 7. Each pair in a list has such an early difference, requiring five distinct states. The [replay](records.py) checks each pair.

**Claim.** The word `00100101` has probability at most $1/3$ with four states. Suppose it exceeds $1/3$. The same first-difference test forces the first six maximizing states to be `012013` up to relabeling. To see this, each of the sets $\{0,2,5,6\}$, $\{2,3,5,6\}$, $\{0,2,4,5\}$ and $\{1,2,3,5\}$ needs four different owners. Comparing the first two forces $h_0=h_3$. The third forces $h_4=h_6$ and the fourth gives $h_1=h_4$. Put $t=M_4$.

Start at $h_1$ and emit `01`. Let $A$ be the probability of this prefix and $p$ the probability of both emitting it and returning to $h_1$. After this prefix the required continuations of suffixes 1 and 4 are suffixes 3 and 6. They are incompatible. At each other state the sum $q_3+q_6$ is less than $2/3$ because that state already maximizes one of 0, 2 or 5, incompatible with both. Consequently
$$
2/3<M_1+t\le(2A+p)/3\le A,\qquad p>1+3t-2A.
$$
At $h_1$, suffix 3 starts with `00`, so $q_3(h_1)\le1-A$. At the other states $q_3\le M_3\le t$. Put $u=1-A<1/3<t$. Then
$$
M_1\le p u+(A-p)t\le2t-3t^2-u+2u^2
=\tfrac13-3(t-\tfrac13)^2-u(1-2u)\le\tfrac13.
$$
This contradicts the assumption.

## Testing all eight starting phases

Seven answers distinguish the eight rotations of `10010100`. The next 57 begin at some left rotation $j$ of that same pattern, counted from zero. Let $A,B,C,D$ here denote the words `010100100`, `0100100101`, `00100101`, `0100101`. Their respective probability ceilings are $1/4,1/4,1/3,4/11$. The last word has deterministic complexity five. Each row specifies disjoint factors. Quoted bits are skipped. Discard any unneeded tail.

| Phase $j$ of the next 57 | Skip at start | Then read | Upper bound |
|---|---:|---|---:|
| 0, 1, 2 | $2-j$ | $A$ `1` $B C^4$ | $1/1296$ |
| 3, 4 | $4-j$ | $B C^4$ `0010` $A$ | $1/1296$ |
| 5, 6 | $6-j$ | $C^7$ | $1/2187$ |
| 7 | 0 | $D C^6$ | $4/8019$ |

Thus **each possible phase** satisfies the same ceiling of $1/1296<(4/11)^7$. Using only the general $4/11$ bound would give six disjoint factors on two phases. The return to $h_1$ is what recovers the extra power. Condition on any recognized seven-bit prefix of positive probability. The bound holds on the conditional continuation and hence also after averaging over prefixes, rejecting unrecognized ones.

## The one-tick comparison on these records

Both parts of PC-005056 hold for each of these 64-bit S words and each 57-bit continuation at **every** size $1\le d<8$. Here we apply our earlier two-factor argument. All eight rotations have $D=8$ even on the first 16 letters and again on the next 16. Put $m=\lceil8/d\rceil$. In each factor at least $m$ of the first eight incompatible suffixes share a maximizing state. Their probabilities sum to at most one, and each is at least the maximum probability of the whole factor. Thus two disjoint factors give a ceiling of $1/m^2\le1/4$.

For the comparison word `00000001`, move around a $d$-cycle at every step. Give a chance $1/m$ of emitting a 1 at the position visited on step eight, emitting 0 elsewhere. There are exactly $m$ visits there through step eight. The probability of the comparison word is
$$
\frac1m(1-1/m)^{m-1}\ge1/m^2
$$
by Bernoulli's inequality. This proves the comparison. At four states the earlier $1/1296$ sharpens the ceiling for the continuations.

There is also a direct comparison for the short factors $A$ and $B$ with four states. More generally, join two indices $i<j$ when their first difference occurs before offset $j-i$. Whenever this graph cannot be colored with $d$ colors, inequality (1) implies $P_d\le1/4$. If $d<D\le2d$, the same cycle construction at step $D$ has exactly two visits and gives $1/4$. The five-vertex sets above apply with $D(A)=5$ and $D(B)=8$.

The comparison concerns a specified output record under one time-independent classical rule. A different rule at each contact, a new external input sequence, or memory elsewhere in the network can change the odds. The calculation supplies neither a significance level for selecting a pattern from a catalogue nor a quantum interpretation of the clock. It predicts contact counts only. No conversion to elapsed time is used.

Run `python3 -IBS records.py` here. The replay verifies the decompressed archive digest, reads both controls and checks the factors on every phase.
