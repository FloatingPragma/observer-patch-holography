# From work purchases to the rhythm of a free loop

**2a and 2b · Bounded Level 202, seed 1492.** Six observers compare which way they last paid around a ring. The contact map, cyclic door orders and one report of fifteen last doors fix the sequence on both clocks. Work differences measured on separate copies give the turn counts implied by that same map. On the first clock the six strongest nonconstant spectral lines occur at the six neighbour differences in work. On the other clock one drops to sixteenth place. Both fail a test needed to read a decay as a positive Euclidean transfer.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=work-ring) · OW-02 and OW-03

[Free release](../../../../../../../../../../openRSI/community/loop/README.md) · [Chart and purchases](../../../../../../../../../../openRSI/community/loop/PATHS.md) · [Observer tapes](../../../../../../../../../../openRSI/community/loop/reports.gz) · [Reader](check.py)

## The measurement

Keep one resident per station, with 76 million extra at observer 2, and let ordinary service run. Use Community’s separated trips from 7 into the fifteen core workers at 0. Each trip clears before the next. Follow the payment by matching its sender, receiver and directed ordinal. Each visit has one receipt and one issue.

Start just before 0’s 513th receipt from 7. Read at every receipt of 0, and separately only at receipts from 7. At each cut the six observers in the order **0, 3, 10, 25, 12, 5** score their last issue before that receipt. Give +1 for paying the next around the ring, −1 for the previous and zero for leaving the ring. Let $Q$ be the square of the sum. The observers pool their records afterward.

Use the known contacts and cyclic door orders, one initial report of all fifteen last doors, and the work measurements below. Withhold all subsequent answers and which receipts came from 7. The reconstruction matches every mark, including the part beyond the first circuit. The balance equations below also determine the turn counts directly from the map. The comparison tests the separated trips, contact list and cyclic service order. Only the ranking of the spectral peaks tests whether those six differences also dominate the squared score.

| Clock of 0 | Shortest period of Q | Recorded marks including the initial one | $9\to4$ pairs per circuit | $4\to9$ |
|---|---:|---:|---:|---:|
| From 7 | 1,566,624 | 1,697,627 | 110,066 | 52,892 |
| All receipts | 2,292,891 | 2,484,626 | 186,012 | 124,628 |

This is a retrospective calculation. Work purchases on settled copies supply the calibration. They are separate from the free run.

## The clock conversion

Use the first two purchases at 0. The second gives $N=1,566,624$ more entrances including returns from 7. At each station $i$, the three issue counts increase by the same number $q_i$ per door. On the ring these numbers are

$$
(764297,373395,192952,133104,161992,352872).
$$

Put zero at exits and outside the core. Balance gives $3q_i-\sum_{i\to j}q_j=N[i=0]$. Use modulus $m=q_0$. For each station except 0, advance its reading by $q_i-q_j$ when it issues to $j$. The three increments sum to zero. Set the reading after door two to zero, numbering from zero. The last numbered door therefore fixes the reading.

**Why this predicts future readings.** Add those fourteen readings modulo $m$. After a payment from 0 to $j$ the increments telescope until the next receipt at 0. The sum advances by $q_j$ whether the trip returns directly or ends at an exit, since both terminal values vanish modulo $m$. Over three successive issues of 0 the advance is $3m-N$, coprime to $m$.

The other fourteen workers’ last doors point along paths ending at 0 or an exit. This holds initially and persists because on a new cycle each touched successor would have had to issue later. Removing 0 breaks the ring. To enumerate possible lists it suffices to forbid mutually pointing pairs. The reader checks that exactly one list gives each residue. This static table and 0’s own cycling door determine Q at each position without replaying the intervening payments.

To tell which marks came from 7, follow 0’s last issue along the last doors. Each successive door on this path was used later until the trip reached 0 or left the core. Only in the latter case is the next receipt from 7. Its successive gaps on the all-receipt clock are 1, 2 and 3, respectively 1,013,277, 380,427 and 172,920 times. Even rounding a constant spacing with a fixed offset to integer dates can give only two adjacent gap sizes.

## What the spectrum predicts

The integer chronology above fixes every Fourier coefficient. The following rankings are numerical checks by discrete Fourier transform on one period, counting positive frequencies once. We identified the pattern after inspecting the spectrum. On the from-7 clock the six largest nonconstant peaks in descending amplitude are at

$$
180443,\ 390902,\ 411425,\ 59848,\ 190880,\ 28888
$$

cycles per circuit, exactly the six $|q_i-q_j|$ for ring neighbours. Divide by $N$ for cycles per receipt from 7. On all receipts divide by $3m$. Five of the six stay in the first six. The 411425 line falls to sixteenth and $q_0+q_3=1137692$ rises to fifth, where subscripts name observers. Sampling all arrivals changes the comparison.

## Can the correlations price an excitation?

Use each starting position of a period equally. This makes the sampled statistics stationary. The observed continuation verifies the lag products even across the period end. The unequal ordered pair counts above break time reversal for this time-even score.

| Clock | Normalized centred lag one | Lag two | Lag three |
|---|---:|---:|---:|
| From 7 | 0.237020 | 0.034521 | −0.043657 |
| All receipts | 0.401503 | 0.194404 | 0.001229 |

For a positive self-adjoint transfer with correlations $r_j=\langle v,T^j v\rangle$ and unit vector $v$, Cauchy–Schwarz gives $r_2\ge r_1^2$ and $r_1r_3\ge r_2^2$. The first inequality fails on the first clock. The other clock passes it but fails the second. Both miss the single oscillation prediction $r_2=2r_1^2-1$. The reader checks all signs with integers. A superposition of harmonics on a classical periodic signal remains possible. The link between work and the rhythm follows from counting payments on this map. An independently measured excitation energy and a physical duration remain open.

**Why some failure is inevitable for this particular test.** For an exact repetition with period $p$, the normalized correlations obey $r_p=r_{2p}=1$. A positive self-adjoint transfer would give $\lVert(T^p-I)v\rVert^2=r_{2p}-2r_p+1=0$. On its nonnegative spectrum only 1 has $p$th power 1. Thus $Tv=v$ and $r_1=1$, which a nonconstant periodic reading with equal weight at every start cannot satisfy. The short lags show how soon this particular comparison fails. The argument leaves other observables, other ensembles and real-time evolution open.

Run `python3 -IB check.py` with NumPy.
