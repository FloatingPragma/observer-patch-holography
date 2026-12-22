# One instrument inferred from payment records

**In this opening, the observers can recover the local rule for recorded replies, up to a change of predictive coordinates.** The sense of each quiet load turn is averaged with its opposite. The reconstruction needs no time labels on distant events. Its input consists of path probabilities, two short comparisons on home 13's own clock, the contacts and the specified model class. The calculation concerns [Duet](../../SPEC.md) on settled L0. The final law remains open.

[Paths chosen for inversion](WORDS.md) · [Native probabilities](paths.py) · [Reader](inversion.py) · [Reply rule](instrument.py) · [Direct comparison](certificate.py)

## 1 · Substrate

### What is assumed

Use the [one-half opening](README.md). An upper holder answers ready with probability $q$, an empty upper home with probability $d$. Both rates are unknown, with $0<q<d<1$. These hands remain upper and have identical readiness on every vector within that sector. At the one lower home $b=13$ retain the nine real coordinates of a three-dimensional density matrix. They enter only in the forward proof. The inverse works with probabilities of future records.

Write $t$ for the trace row and $s$ for the initial lower mixture. A ready outcome acts on the unnormalised column by $d S$ at the floor and by $q S$ while holding. A common amplitude phase cancels. This factorisation is a hypothesis satisfied by the exponential price rule. Write $D_0,D_1$ for each sum of ready and wait maps before any turn. Let $U_k$ be the average of the two quiet conjugations on the edge to partner $k$. The lottery, the known order of operations and the class of local updates are supplied. The rates, turn matrices, mixture weights and signed angle are absent from the reader.

### From one payment to the next

Use lottery weights out of 1,200. There are 165 questions at each home, 26 load offers per contact, 75 face questions at one home and two offers per directed reserve transfer. Let $w=2dq$. Let $A_h$ be 1,200 times identity minus the sum of branch maps in lottery weights on which **no payment leaves** holder $h$. Then $A_h^{-1}$ sums all stays in those units. It exists since every history gives a positive lower bound on departure within the next offer.

There are only five cases. Write $F$ for any holder outside 13 and its three partners, $k$ for one of those partners and $b$ for 13. Put $C_k=26d(I-U_k)dS$. Summing all replies gives

$$
\begin{aligned}
 A_F &=165(I-D_0)+\sum_k C_k+3wI,\\
 A_k &= A_F+(q/d-1)C_k+w(S-I),\\
 A_b &=165(I-D_1)+(q/d)\sum_k C_k+3wS .
\end{aligned}
$$

For instance when $k$ holds the half, that partner is less likely to approve a turn at $b$. Only one of the three payment edges out of $k$ involves $b$. When $b$ holds the half, its own ready map changes on all contacts. No face can spend in this opening.

Set $X=w A_F^{-1}$ and $Y_k=w A_k^{-1}$. A specified payment out of $F$ has update $X$. Leaving $k$ for either exterior home has update $Y_k$, and leaving for $b$ gives $S Y_k$. At $b$ each possible destination has the same update $W=w S A_b^{-1}$. The three exit alternatives are exhaustive, so $tW=t/3$. Put $J=W S$. A passage from $k$ through $b$ to any specified partner, including back to $k$, has update $J Y_k$.

## 2a · Observer measurements and effective fields

### Nine coordinates from one starting point

Launch from 2 to 9, then follow successive payments without stopping even if 2 is reached again. The initial column at 9 is $s$. Let $B=Y_{18}X$ be the loop 9–18–9. For each inserted path with map $T$, measure the joint prefix probability

$$
 H(T)_{ij}=t B^i T B^j s,\qquad 0\le i,j\le8 .
$$

Read the rightmost operation first. The clock conditions in the last two paths are part of the event. Never discard a trial that misses a required path. Following the earlier [memory argument](../radar/MEMORY.md), factor $H(I)=O C$ with rows $tB^i$ and columns $B^j s$. Nonsingularity implies that $H(T)H(I)^{-1}=O T O^{-1}$. It also proves that fewer than nine real coordinates cannot give this time-independent linear representation. It gives no lower bound for arbitrary nonlinear models.

The [reader](inversion.py) changes the two bases by elimination at the midpoint and applies the changes to the full input intervals. With left and right changes $L,R$, invert $L H(I) R$. The initial column is $L H(I) e_0$ and the readout row is $e_0^\top H(I) R (L H(I) R)^{-1}$. The inverse is certified on the enlarged intervals. The following identities hold in either basis.

| Insertion at 9 | Update |
| --- | --- |
| Empty path | $I$ |
| 9–18–9 | $B$ |
| 9–2–9 | $X^2$ |
| 9–2–1–5–19–9 | $X^5$ |
| 9–19–14 and back | $X Y_{14} X^2$ |
| 9–2–3–8–17–12 and back | $X^4 Y_{12} X^5$ |
| 9–18–13–18–9 | $Y_{18} J B$ |
| Same, payment on 13's first question | $Y_{18}(w/165) S^2 B$ |
| Same, approved face at 13 then immediate payment | $Y_{18}(w/165)(75q/165) S^3 B$ |

The first seven rows determine $X=X^5(X^2)^{-2}$, all three $Y_k$ and $J$ by removing the known factors. **They already determine the payment routes** between exterior senders. They require no elapsed counts. The two remaining rows split the passage through $b$ into the incoming filter and the operation on the way out.

### The two clock calibrations can also be withheld

Remove $Y_{18}$ on the left and $B$ on the right of the last two rows. Denote the results by $M_0,M_1$. Conditional on a question at 13, a directed transfer to 18 has weight $2/165$ and needs both approvals. A face has weight $75/165$ and needs only 13's approval for the test. While 13 holds the spare, an intervening question missing 13 cannot move it or alter its hand. Hence

$$
 R_1=(165/75)M_1M_0^{-1}=q S,\qquad
 q=\frac{t R_1 s}{3 t J s},\qquad S=R_1/q,\qquad
 w=\frac{165 t M_0 s}{t S^2 s},\qquad d=w/(2q).
$$

The second identity uses $tJ=t S/3$. This further inversion was added after the initial test with calibrated upper rates. It is an exact consequence within the assumed class.

For the phase interpretation assume two distinct readiness levels in the triplet of multiplicities one and two, with the higher rate repeated. Both have positive initial weight and the filter is scalar within each level. Set $m_i=tR_1^i s$. These are moments of a two-point distribution. The sum and product of its rates $u<v$ are

$$
 u+v=\frac{m_3-m_1m_2}{m_2-m_1^2},\qquad
 uv=(u+v)m_1-m_2.
$$

On operators within the levels the eigenvalues are $u$ once and $v$ four times. Between them there are two copies each of $\sqrt{uv}e^{\pm i\theta}$. Thus $\cos\theta=(\mathrm{Tr}\,R_1-u-4v)/(4\sqrt{uv})$. The trace here is of the nine-coordinate map. No choice of angle sign or whole turns is resolved by this cosine. The [rates](README.md#a-clock-gap-without-an-input-clock-rate) give the phase magnitude, $\log(v/u)$ and $2\log(d/q)$ separately.

### Recovering individual replies

The reader now knows $A_F=w X^{-1}$, $A_k=w Y_k^{-1}$ and $A_b=w S J^{-1} S$. Subtract the first two equations for the stays to recover each $C_k$, since $q/d\ne1$. The first and last equations give $D_0,D_1$. Subtract the ready maps to obtain the two wait maps. When both approve a load question with partner $k$ the lower operation at the floor is

$$
 U_k dS=dS-C_k/(26d).
$$

Multiply by $q/d$ if 13 holds the half. The partner contributes its own approval probability. This recovers the local reply rule averaged over the two load settings. The rate data cannot by this argument split that average into operations at specified senses. Similarity of the predictive coordinates gives no unique internal basis.

A [branch test](test_return.py) uses the native executable with the half initially at 9. Move 9→18, compare 18 with 13, move 18→13, compare 13 with 12 then 14, move 13→14, compare 13 with 18 and finally move 14→19. All earlier answers must be ready. On the next load offer between 13 and 14 ask for 13 to wait and 14 to approve. The probability of the entire answer sequence given the specified offers, averaged over load senses, is 0.034400914. Interchanging the two comparisons while 13 holds the half gives 0.034416645. This is a separate [order test](../radar/MATCHED_ORDER.md) with one spare and a stationary lower hand. The native check sums the three opening rays and both settings on each successful load. It also checks all four last reply pairs on load and reserve offers at three prefixes.

## 2b · Observer comparison

### From the recovered rule to a withheld clock

Keep the nineteen homes other than 13 as payment boundaries. Use $X$ on every exit from an exterior home. At $k$ use $Y_k$ on each exterior exit and $J Y_k$ for each of the three possible next homes reached through 13. This includes a return to $k$. For each sender stop on the first arrival there. The probability of absorption in a bounded number of payments has a uniform positive lower bound. Summing the resulting geometric series therefore gives both the return probabilities and the total incoming columns at every relay.

For each incoming column $x$, the expected questions during its stay are $(165/w)tXx$ or $(165/w)tY_kx$. If the next transfer goes through 13, include the unconditional contribution from 13 of $(165/w)tS^{-1}JY_kx$ at that step. This is $165t A_b^{-1}S Y_k x$ and already includes all three possible exits. Add the question means and multiply by $d$ for the [sender's tick prediction](LOCATION.md#predict-every-relay-from-one-sender). There is no common physical time in this argument.

To predict **ready ticks** during those stays at 13, use $(165/(2d))t JY_k x$. Indeed the particular exit back to $k$ has exactly $2d/165$ times the expected ready count, since the transfer requires approval at both ends and the empty partner is upper. This formula includes time spent on stays that end through other partners. The [direct calculation](certificate.py) instead evaluates 13's ready filter against the sum of holding densities before every offer.

### Numerical audit

The 729 entries of the nine tables include repeated probabilities. The [forward calculation](paths.py) encloses each in geometric coordinates, rounds to 60 decimal places and gives the reader a radius of $10^{-60}$ on each entry. It uses 420-bit ball arithmetic. The smallest entry is about $1.78\times10^{-20}$. The reader verifies all inverses. Intermediate answers use no unrounded input. The [direct calculation](certificate.py) instead uses 176-bit arithmetic, kills every branch reaching the sender and keeps the full 19-holder density until first return. It uses the [existing geometric channel](../radar/bounds.py) with the home labels permuted and all local axes preserved. The [separate renewal check](renewal.py) uses the native numerical score basis and one whole-sphere inverse with a different absorbing boundary at each reading.

The input precision is a sufficient bound. It is far beyond the uncertainty of the stored runs. The result establishes identifiability on this domain. It leaves statistical efficiency, stationary proper time, a gravitational source law and a moving mass shell open.
