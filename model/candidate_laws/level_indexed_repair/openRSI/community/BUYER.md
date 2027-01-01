# Can P see the proposed change on consecutive sends?

**2a and 2b · [Four readers](../../experiments/tidal_shape/reply_area/four/README.md) · [Replay](buyer.py)**

P sends to A. Before the next send to A, P records a one if A has paid P back, a zero otherwise. With D attached to C, **two successive answers rule out a stationary interpretation of the proposed change of shape**. Its reweighted records would give different frequencies for 01 and 10. Those counts on any one binary record differ by at most one. With D attached to A the shortest test needs six or seven bits, depending on placement.

This matters for the [entropy comparison after D reports](CONDITIONAL.md). [Two marks at W](MARKS.md) already suffice for its derivative. Changing how often D pays W can meet that entropy equation. No such change, even with all six independent redistributions available below, makes the reweighted records describe a stationary sequence of sends. A new physical drive retaining the shape equations would have to change some other readings too.

## What P can check

Use the [5,400-unit preparations](../../experiments/tidal_shape/reply_area/four/PLAN.md). Name the placements by site C, respectively 33 at Level 2 and 5 and 138 at bounded Level 202. Each payment from P to A starts one separated trip. The replay rejects overlaps. Match P's send with A's receipt, counting entrances 82–136 and 137–191 on A's receipt clock. Just before each send use P's previous $k$ completed repayment bits in chronological order. Match these to the last doors at A, B, C and D before the corresponding trip. The replay uses actual preceding bits, including those before entrance 82.

The 24 recorded tours give the reference. At either attachment the three placements have exactly the same frequencies of all 55-bit histories, hence of all shorter histories. The order of sends supplies no elapsed time. Repeated tours and alternative traversals check the comparison on the same preparations.

Use the [fixed-volume comparison](../../experiments/tidal_shape/reply_area/endpoints/README.md#fixed-volume-derivative). In path order U–B–W–D, $X$ indicates U used its spare and $Z$ indicates W paid D. D's last payment distinguishes the exterior patterns within a class $XZ$. Write the mean multipliers per pattern in order $00,01,10,11$ as

$$
 (1,v,u,uv),\qquad u=a-2,\quad v=3(c-2)/2,\quad (3a-1)(3c-1)=56.
$$

Here $a$ is the joint frequency of B and W using their selected exits divided by the triple frequency $3/55$. At the reference $a=3$, $u=v=1$, $u'=1$ and $v'=-21/16$ per unit of $a$. There are $(3,2,3,2)$ patterns with $(8,5,5,3)$ completions each, respectively. Add arbitrary real offsets summing to zero within each class. Each pattern gives all its completions the same multiplier, retaining their recorded histories. The total is $24+10v+15u+6uv=55$. Thus each completion has 55 times probability derivative $X-21Z/16$ plus its pattern's offset derivative. These variations are mathematical selections of entrances. The tours measure no derivative. A phase and the preceding history stay paired throughout this test.

## One score evaluated twice

Take the preceding $k$ bits. Apply a score $F$ to the first $k-1$ bits and to the last $k-1$ bits. Subtract the second answer from the first to give $B$. In stationary sampling over consecutive sends, $\mathbb E B=0$. On a closed tour the sum telescopes exactly. On $m$ successive sends the mean has magnitude at most $(\max F-\min F)/m$.

All unlisted scores are zero. The table gives exact predictions for the reweighted records, with arbitrary redistributions.

| D touches | Site C | $k$ | $F$ on the shorter word | $55\,\mathbb E B$ | $880\,(\mathbb E B)'$ |
|---|---|---:|---|---:|---:|
| C | 33, 5 | 2 | $+1$ on `0` | $(15+6v)(1-u)$ | −336 |
| C | 138 | 2 | $+1$ on `0` | $(6+2v)(1-u)$ | −128 |
| A | 33, 5 | 7 | $+1$ on `010011`, `010101` and $-1$ on `110010`, `101010` | $6(2+u)(v-1)$ | −378 |
| A | 138 | 6 | $+1$ on `00100`, `01001`, $-1$ on `10010`, $+3$ on `10101` and $+2$ on `11001` | $6(v-1)$ | −126 |

For a direct check, sum $B$ over the completions of each individual exterior pattern. In the four rows these sums, listed by class, are

$$
 (5,3,-5,-3),\quad(2,1,-2,-1),\quad
 (-4,6,-2,3),\quad(-2,3,0,0).
$$

Every pattern in a class gives the same sum, so the offsets cancel exactly. Multiply by the pattern counts and class means to obtain the table. Since $v-1=21(1-u)/(2(5+3u))$, each obstruction holds on **both sides** of $a=3$ wherever the means stay positive. The drift changes sign at the reference.

This gives a quantitative test for a new stationary drive. For any stationary distribution of $k$ bits, the total variation distance from the selected distribution is at least $|\mathbb E B|/R$, where $R$ is the range of $B$ over all binary words. The ranges in table order are $2,2,4,6$. This follows by rescaling $B$ to $[0,1]$. At least that much probability must move among the histories if the drive is to produce the prescribed change of shape at every send while keeping the same binary readout. A change in sampling or a transient could avoid the stationary premise.

## Why a shorter history can pass

A $j$-bit distribution is compatible with some stationary binary sequence exactly when its first and last $j-1$ bits have the same distribution. For sufficiency, use those shorter words as states. Give the transition from a prefix to its overlapping suffix the mass of the full word divided by the prefix mass. Ignore zero-mass states. The common marginal is invariant. This constructs a binary process only. Producing it on the repair law is a separate question.

Here are explicit controls on one fewer bit. Write $g=1-v$ and $h=u(1-v)$. Each triple $(d,e,f)$ of offsets for a fixed $X$ adds $d,e,-d-e$ to the $Z=0$ patterns where D uses outlet 0, outlet 1 or pays W. For $Z=1$ add $f,-f$ to the two outlets. List the triple for $X=0$ first and the one for $X=1$ second.

* With D at C, the one-bit balance is automatic.
* With D at A and C at 33, balance all six-bit histories with
$$
 (32g+18h,-16g-9h,21g+12h),\qquad
 (-60g-34h,30g+17h,-42g-24h).
$$
  For site 5 exchange the two outlets throughout, taking $(d,e,f)$ to $(e,d,-f)$.
* With D at A and C at 138, balance all five-bit histories with
$$
 (-4g-h,2g+h,-3g),\qquad(-2h,0,-3h).
$$

The [replay](buyer.py) verifies every prefix and suffix equality by linearity on the four basis vectors of the class means, using $g=1-v$ and $h=u-uv$ as differences of means. The offsets vanish at the reference. Positivity follows in a two-sided neighborhood by continuity, with explicit checks at $a=3\pm1/512$. A common balanced five-bit distribution also exists across all three placements with D at A. Thus each first failure in the table is sharp for the stated binary observations.

## If entrances may be selected

A separate question dispenses with stationarity. Can the three placements give P the **same response** to the same change of $a$? Allow independent redistributions at each placement. Equality is an extra prediction to test. Matching reference frequencies does not require matching responses.

| D touches | Compared placements by C | First length forcing different derivatives | $880$ times the score derivatives in placement order |
|---|---|---:|---|
| C | 33, 5, 138 | 2 | −84, −84, 124 |
| A | 33, 5, 138 | 8 | 198, 198, −54 |
| A | 33, 5 | 16 | 0, 48 |
| C | 33, 5 | 44 | −84, 42 |

For two bits, count `00`. For eight, give $+1$ to `01100100` and `10010011`, $-1$ to `00101010`, `00110010`, `01010010` and `11001001`, and $-2$ to `00100110`. All other words score zero. At 16 bits count membership in `0110010101001010`, `1010011001001100` and `1010101001010100`. The six longer words are in [the replay](buyer.py).

As before, summing each score by pattern eliminates every redistribution. In table order, 55 times the first placement's mean minus 55 times the last one's is

$$
 (9+4v)(1-u),\qquad 6(1+u)(1-v),\qquad
 3(1-u),\qquad 6(v-1).
$$

The function `controls` constructs matching full distributions one bit shorter in each row. Verification on the four basis vectors proves the identities for nearby finite changes too. In particular the eight-bit separation also applies to each of 33 and 5 compared separately with 138.

### If D's rate is known independently

Take D at C and compare 33 with 5. Let $F$ score `001010010100` by eight and `001001010010` by minus five. Write $p_5$ for the frequency of D paying W on the placement with C at 5. Counting each pattern gives

$$
 55(\mathbb E_{33}F-\mathbb E_5F)
 =24-16v+15u-10uv-55p_5.
$$

Thus agreement through 12 bits forces $55p'_5=626/16=313/8$. This excludes the [conditional entropy requirement](CONDITIONAL.md) near $1.00787$. For any prescribed common first derivative of the D return frequency, eleven bits can agree. The replay uses a free shift $t$ with $55p=8+5u-8t$ at both placements. It verifies the identity at $t=0$ and $t=u-1$, hence for arbitrary shifts by linearity. The seven-bit agreement with D at A also admits any common D rate. These are selected samples. A stationary realization would first have to overcome the shorter balance obstruction above.

Run `python3 -IBS buyer.py` here. It checks the book digest, the 24 tours, all individual pattern sums, the unchanged work geometry and the shorter controls using rational arithmetic.
