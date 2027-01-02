# The hold that must erase the fringe

**2a and 2b · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · OW-26/27.** At 19 or 40 ask whether the last receipt raised the count learned from the opposite station. Suppose a freely evolving internal clock reproduces these binary readings at the proposed dates. If copies of that clock travel on two stationary arms, there is a particular whole number of purchases at which the unread clock must erase spatial interference. Two candidate clocks make different predictions. Neither requires a known frequency or a signed phase reading.

| Local prices | Hold in repeated periods | Normalized squared contrast W | Another hold | An attainable W there |
|---|---:|---:|---:|---:|
| 20 and 19 | 39 | 0 | 58 | 1/2 |
| 59 and 57 | 58 | 0 | 39 | 1/2 |

These are conditional predictions. The replay establishes the binary readings and the order checks. It does not establish proper durations, an isolated clock realizing the readings or a measured contrast. A bright fringe at just one of the two holds can rule out one explanation. Two dark fringes are inconclusive.

[Seven preparations](SEVEN_PLAN.md) · [Native records](seven.json.gz) · [Earlier prices](MARK_PRICES.md) · [Interference calibration](../../clock/VISIBILITY.md#records-and-test) · [Exact replay](dark_holds.py)

## The same local record on two proposed clocks

Use the bounded Level 202 opening 1486, command, shift and route zero, thresholds 113 and 118. Compare within priority, then repeat at the other. Count receipts from the first clearance without resetting. Let $m_i$ be the latest mark from the other station at local receipt i, subtracting the opposite initial count (122 for 19's reader, 121 for 40's). For $i\ge 2$ report one if $m_i\gt m_{i-1}$ and zero otherwise. Try assigning receipt i the local date

```math
t_i=pi+q m_i.
```

Let $L=198$ and $R=150,147,144$ be the respective numbers of receipts at 19 and 40 per purchase. In one preparation use the same prices p and q at both stations, in matching proper time units. Each proposed clock increases strictly. From the last receipt of purchase one onward, corresponding receipts one purchase apart differ by

```math
A=pL+qR\quad\text{at 19},\qquad B=pR+qL\quad\text{at 40}.
```

Both assignments admit a comparison respecting every endpoint mark and the order of the purchase cuts. The replay checks this by multiplying 19's dates by B and 40's by A. There is even an assignment in which all the terminal receipts align. Add $2q$ to the dates at 19 and $4q$ to those at 40 before the conversion. The last marks are two and four short of the respective opposite totals, so purchase j ends at local dates $jA,jB$. The reader checks that all opposite-mark comparisons stay strict. These fixed offsets leave every interval and every comparison within one detector unchanged.

The **physical** assumption is that corresponding stationary windows have these proper lengths, hence ratio $A/B$. Use n complete periods on each arm. The two holds are set by counting windows on each preparation separately. They need no common duration across preparations and no interpolation between receipts. The local [trigger rule](DETUNING.md#where-19-and-40-can-trigger-the-pulses) identifies the counts before purchase two. Establish the matched windows, offsets and transport separately. The order test alone cannot synchronize the arms.

## Two answers from the first purchase

Write $d=L-R$. The following pairs of local receipts have **both** ordinal difference d **and** opposite mark difference d. In each pair the answers differ.

| Station | Receipts | Marks after subtraction | Answers |
|---|---|---|---|
| 19 | $75,\ 75+d$ | $91-d,\ 91$ | 0, 1 |
| 40 | $97-d,\ 97$ | $77,\ 77+d$ | 1, 0 |

Thus either pair spans $(p+q)d$. The excess duration at 19 over 40 on n periods is $n(A-B)=n(p-q)d$. The two lengths match when $n=(p+q)/(p-q)$. This gives 39 and 58. For the proposed prices the reader checks the complete 104-purchase records and the table on every row, separately at both priorities.

## What a passive clock predicts

On the chosen preparation let a clock with fixed Hamiltonian H start in a pure state $\psi$ and evolve freely, $U(t)=\exp(-iHt/\hbar)$. A fixed binary test at the chosen station must give each registered answer on a separate identically prepared copy stopped at the assigned date. No additional timing or mark input may enter the detector. The detector may differ at 19 and 40. A sharp answer at one date and the opposite sharp answer at another require orthogonal clock vectors. By stationarity the overlap is

```math
c(t_j-t_i)=\langle\psi,U(t_j-t_i)\psi\rangle=0.
```

In the interference experiment use the same preparation and evolution. Split the paths coherently and hold the internal clock at the two stations. Leave it unread. Require the arm evolutions to differ only by the proper durations under H up to scalar phases, with common transport removed. Check external overlap, losses, phase stability and a nonzero matched equal-evolution reference. The spatial interference term is multiplied by the inner product of the internal vectors, by summing over any orthonormal internal basis. Thus $W=|c(n(A-B))|^2$. The two answers on just one station give the zero. A mixed input works as well by purifying and leaving the extra system untouched.

If each stop errs with probability at most $e\le 1/2$, decompose the inner product using the two positive detector effects. Cauchy–Schwarz bounds its magnitude by the sum of the square roots of the paired outcome probabilities, at most $2\sqrt{e(1-e)}$. This follows by writing the two binary probability amplitudes as unit vectors in the first quadrant. Their angles differ by at least $\pi/2-2\arcsin\sqrt e$. Hence $W\le4e(1-e)$ at the matched hold. With energy width D of the occupied levels, the exact orthogonality also requires $D(p+q)d\ge\pi\hbar$, since phases on a shorter arc lie in an open semicircle. If the proper difference misses the stop interval by at most h, add $Dh/(2\hbar)$ to the amplitude bound after removing the midpoint energy. Use an independent width bound and include reference and detector error before rejecting a fit.

A detector driven by the incoming messages can simply report the bit as it arrives. Such a detector does not meet the free clock premise. In particular the archive by itself admits a separate stationary internal variable with no effect on the messages and full visibility. Controlling the attachment to the clock being split is essential.

## Why the other hold can be bright

For one local word with integer dates, a positive integer lag m forces a dark fringe for every such passive clock **exactly when** two opposite answers are separated by m. Necessity here means that in the absence of such a pair there exists a clock with nonzero visibility. To see this, take an orthonormal cyclic basis with period Q large enough that the dates and all indicated translates stay below Q. Use a unitary shifting by one site per date unit. A time-independent Hamiltonian exists by taking phases of its Fourier eigenvalues, with energy width below $2\pi\hbar$ per date unit. Start in an equal superposition of sites 0 and m. At each sampled date t the translated support consists of t and $t+m$. Supports for different answers are disjoint precisely because no opposite pair has lag m. Assign the observed answers to those sites by one fixed diagonal detector. The overlap at m is $1/2$.

For each proposed clock, among 1 through 103 complete periods, the displayed dark hold is the **only** one forced this way on every row and for either choice of local word. This is a statement about requiring the clock to reproduce one station's word at a time. The replay tests all lags. Each is shorter than one local period. From receipt L at 19 or R at 40 onward, dates repeat up to translation and bits repeat exactly. Therefore any such pair appears within the first three purchases.

At the other displayed hold, with $m=n(A-B)$, neither m nor $2m$ joins opposite answers **at either endpoint**. Use one clock with initial amplitudes $1/2,1/\sqrt2,1/2$ at sites $0,m,2m$. Both detectors can be assigned as before. The overlap at m is $1/\sqrt 2$, giving W of one half. The integer $Q=2^{22}$ suffices for all the observations and translates here. Alternatively start at site zero alone to get dark fringes at both holds. These finite examples establish consistency. Their many levels are supplied.

## How much space does the whole word require?

Even for one trial, opposite answers at many lags constrain the clock. At 19 put $s=4p+3q$. At 40 put $s=2p+3q$. For each station the replay finds opposite answers in the first three purchases at every lag $s,2s,\ldots,(n-1)s$ for the following n, for both price pairs in this test.

| R | n on 19 | n on 40 |
|---:|---:|---:|
| 150 | 99 | 51 |
| 147 | 99 | 54 |
| 144 | 49 | 57 |

The n translates of the initial vector starting at zero with step s are mutually orthogonal by stationarity. The orbit therefore needs at least n occupied energies, since each energy contributes just one vector to the orbit even after purification. The [two-stop test](FOUR_LEVELS.md) asks less of the clock.

## A preparation cost

One fixed passive clock cannot start identically on every purchase setting. In row 1 and row 4, for instance, 19's receipt 10 has the same relative mark 7 but opposite answers. Its date is $10p+7q$ in both rows. This assumes a common origin at clearance.

More precisely, require one H and one fixed binary detector per station throughout each proposed calibration. Use the **same input** for both stations on copies of a given preparation. At least five mutually orthogonal preparations are necessary and five suffice. Group the [rows](SEVEN.md) as 1, 2 with 3, 4 with 5, 6, and 7. The replay checks equality of both dated words within each group. For every two different groups at least one station has opposite answers at the same date. This forces orthogonality at that date, hence also at the origin by unitarity. Conversely, give each group its own orthogonal label and use the cyclic construction in the corresponding subspace with one fixed detector per station. No label need change during the hold. This counts distinguishable inputs, leaving the total dimension of a minimal clock open. The fitted preparation labels are additional information. No autonomous mechanism for selecting them at the opening is established.

Run **python3 -IBS dark_holds.py** for the dates, forced holds, compatible controls and input distinctions.
