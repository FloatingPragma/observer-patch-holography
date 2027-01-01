# One return that passes the longer test

**2a · Observer 8, bounded Level 202, seed 1486.** On the [same seven-worker releases](../README.md), 8 can read a second signal without touching the drive. Count a click when **3 paid 8 in this intake and 8’s first issue after the intake goes back to 3**. Each intake contains one payment from 19. No grant list, remote clock or opening door is needed to count.

The [two-detector comparison](joint/README.md) tests joint reversal. A [purchase at 19](coincidence/README.md) reads two arrival times together. With a second sponsor, [four early periods](arms/README.md) predict later work, pulse timing and two round trips.

The [three-observer comparison](passive/README.md) predicts two receipt intervals without a scan. [8 and 3](pair/README.md) show which past readings remain ambiguous.

[Replay the withheld clicks](https://ldc.floatingpragma.ai/?view=openwave&experiment=return-click)

At a half chance of a grant to 23, sampling every 80 intakes gives this binary record a stationary, reversible, positive transfer under the preparation below. It predicts every word, including runs of misses. At 40 intakes the same test fails. Changing the chance to one quarter makes it fail at 80. An ordinary discrete random walk explains the successful reading. Even there a continuous reversible equilibrium process with an instantaneous detector and finite independent sampling intervals cannot reproduce all the correlations.

[Local reader and exact tests](check.py) · [Signed books](../records.json.gz) · [Earlier detector](../README.md#two-follow-ups-after-reading-the-books)

## Predictions on 8’s clock

Given a click, how often does another occur exactly $n$ marks later, allowing any intervening results? With independent grants of chance $p$, write this conditional probability as $r_n$. These are predictions from the supplied timing and grant law. The books are the original fixed lists, used here after looking for a detector.

| Grant chance | Gap | Predicted $r_n$ | Short lists | Long lists |
|---|---:|---:|---:|---:|
| 1/2 | 4 | 0.06250 | 70 | 181 |
| | 40 | $2^{-40}$ | 0 | 0 |
| | 80 | 0.04446 | 38 | 159 |
| | 160 | 0.03149 | 32 | 109 |
| | 240 | 0.02572 | 23 | 82 |
| | 320 | 0.02229 | 20 | 73 |
| 1/4 | 4 | 0.00391 | 8 | 4 |
| | 40 | $4^{-40}$ | 0 | 0 |
| | 80 | 0.00000045 | 0 | 0 |
| | 160 | 0.01817 | 6 | 35 |
| | 240 | 0.00037 | 0 | 1 |
| | 320 | 0.01286 | 10 | 19 |

The last two columns count returns. At half chance the denominators are 1,164 and 3,253 starting clicks, at quarter chance 602 and 1,609. Use marks 66 through $N-320$ for starts. Each chance has 128 short lists across eight openings and 64 long lists at the unmodified opening. Whole lists give the sampling units. At half chance and gap 80 the short estimate is $0.03265\pm0.00530$ and the long one $0.04888\pm0.00319$ using one estimated standard error. Sparse counts can give a zero estimated error even for a possible event. The [reader](check.py) checks that the laboratory can predict all 1,639,680 bits from mark 66 through $N$ using the actual lists and openings. The two receipt priorities duplicate each other.

## A forecast before new releases

We fixed the opening 1486, ordinary priority, 128 new lists of 4,400 marks per chance, and the [forecasts](follow.py) before the follow-up. For each list the laboratory predicts clicks and misses from mark 66 through 4,400. The [reader](held.py) reconstructs them from [8’s book](follow.json.gz) and checks their joint digest before opening the lists. All **1,109,760** predictions agree. For the same six gaps as above, start only at clicks on marks 66 through 4,080.

| Grant chance | Starts | 4 | 40 | 80 | 160 | 240 | 320 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1/2 | 6,504 | 403 | 0 | 278 | 195 | 179 | 166 |
| 1/4 | 3,241 | 16 | 0 | 0 | 58 | 0 | 45 |

At half chance the fraction returning at 80 is 0.04274 ± 0.00236 and at 160 it is 0.02998 ± 0.00228. At quarter chance the order reverses. The finite lists supply a check of the counting law. The exact probabilities require independent grant decisions. [Observer 3](PEER.md) can verify the same clicks on shared transfers. A [deliberate scan](scan/README.md) uses this detector to read a phase and forecast a second harmonic.

Run `python3 -IBS check.py`, `python3 -IBS held.py`, `python3 -IBS peer.py` and `python3 -IBS stride.py`. Run `python3 -IB follow.py` with simulation dependencies to regenerate all new books. The [old acquisition](../run.py) covers both receipt priorities.

## Why this click works

For the proof only, label the workers around the ring $(8,21,38,23,10,3)$. Use the [normalized cyclic doors](../../../../read.py). A phase is a count modulo 40 with weights $h=29(1,4,11,29,36,39)$. A class is a count modulo eight with weights $a=(0,1,3,0,-3,-1)$. Set sponsor and collector weights to zero. For either count, three times each worker’s weight equals the sum over its three destinations modulo the relevant number.

Just before a service of 23 and the associated payments leading to a mark at 8, before any new grant, count the following.

* Count pending excess units with their worker’s weight.
* For each worker add its weight minus the recipient’s weight over each door from the registered first door up to, but excluding, the next door to be used.

An internal payment cancels between the two terms. Whole door turns contribute zero. The sponsored payment from 19 and grant decision $g_t\in\{0,1\}$ at mark $t$ therefore advance the phase by $29+g_t$ and leave the class unchanged.

The key additional fact is **which of those increments 8 can see**. The checker starts from all $3^6=729$ door choices with no pending excess. At each step try both grants, propagate all payments and test the next intake. After twelve steps the 709 reachable configurations form a closed set. On all paths from mark three onward, a click occurs exactly when the preceding grant was one and the phase before this mark equals the value below. Fifteen first transitions violate the formula at mark two.

| Class | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Phase for a click | 16 | 12 | 19 | 15 | 10 | 17 | 13 | 20 |

A click fixes the phase relative to its target. The next $n$ decisions must have $k$ grants with $29n+k=0\pmod{40}$ and the last decision must give a grant. This gives

$$
r_n=\sum_{\substack{1\le k\le n\\29n+k=0\bmod 40}}
\binom{n-1}{k-1}p^k(1-p)^{n-k}.
$$

The same formula holds after conditioning on any observed history ending in a click, since the future grants are independent. The return formula needs no stationary opening.

## A transfer for every binary word

For the stationary test, let the sponsor run alone for a uniformly chosen 64 through 103 marks before the independent grant decisions begin. Use readings from the second such decision onward. The starting phase is uniform because 29 is coprime to 40. The phase stays uniform and the chance of a click is $p/40$. This is a separate preparation from the fixed-start books. The proof applies within funded windows, including the experiment with six decisions before reading in the [earlier test](../README.md). Depositing 12,000 units at 19 suffices for 4,000 marks without counting any returns.

Take $p=1/2$ and $n=80j$ with $j\ge1$. The required $k$ is a multiple of 40. Complementing all decisions preserves this condition and switches the last bit, so exactly half of those walks give a click. Let $U$ be translation by one on the 40-cycle. The total displacement of 80 steps, reduced modulo 40, is a binomial count with its mean 40 removed. Pairing the steps gives the symmetric transfer

$$
T=\left(\frac{2I+U+U^{-1}}4\right)^{40},
\qquad r_{80j}=\tfrac12(T^j)_{00}.
$$

This also describes the binary observations of a uniform walker with transfer $T$, reporting a click only at zero and then with an independent fair coin. For any selected sample times the probability of clicks at all of them is $1/80$ times the product of the successive return probabilities across the gaps. Both descriptions have these products. Inclusion and exclusion gives all words with zeros too. The coin is a representation of the measured process. The observer uses no coin.

The walker and coin together have transition $T\otimes J$ with $J$ the two by two matrix of halves. It is symmetric with eigenvalues in $[0,1]$. Reversing only the order of the binary marks therefore preserves every word probability. For any function of finitely many future marks, conditioning on the central state makes the reflected product an average of squares. Across an edge the product is the quadratic form of $T\otimes J$ on those conditional means. Both are nonnegative. This conclusion covers the binary readings at the specified stride. It gives no symmetry to the full payment books.

## What fails

At half chance 80 is the shortest positive integer spacing that works for this stationary binary detector. At all 79 shorter spacings some multiple gives a negative centred covariance, impossible for a positive transfer. At quarter chance all 80 fail. The [finite test](stride.py) uses at most 1,281 intakes of separation for half chance and 2,613 for quarter chance.


A stationary positive transfer requires the two-click probability to be nonincreasing with separation. At half chance $r_{40}<r_{80}$, and at quarter chance $r_{80}<r_{160}$. The controls violate this requirement. A single undamped sinusoid of unit normalized amplitude also fails at half chance and stride 80. The centered correlation at lag one is $(r_{80}-1/80)/(1-1/80)$, about 0.0324. Its double-angle prediction is negative, while the lag-two correlation is positive.

Even the successful process retains a zero eigenvalue. Let $c_j$ be the probability of two clicks $80j$ marks apart with $c_0=1/80$. The [exact check](check.py) gives a positive definite matrix $(c_{i+j})$ for $0\le i,j\le20$ and a singular matrix $(c_{i+j+1})$ of the same size. The largest gap is 3,280 marks. Scaling by 80 and multiplying row and column $i$ by $2^{80i}$ with one further factor $2^{80}$ for the shift makes elimination integral.

For an instantaneous reading $f$ and a positive self-adjoint transfer $K$, these matrices are the Gram matrices of $K^i f$ and $K^{1/2}K^i f$. Injectivity preserves linear independence. A reversible continuous-time equilibrium evolution at a finite interval has injective transfer, as does an average over finite independent identically distributed nonnegative intervals independent of the process. Every spectral weight $e^{-tE}$ at finite $E$ is strictly positive. Thus this class fails the two matrix tests together. A detector with fresh independent noise at each reading can evade that inference. The supplied grant statistics and intake spacing remain essential. No physical elapsed time or excitation energy follows.
