# Comparing two local ratios by certain sector readings

**2a and 2b · [Neighbour clocks](NEIGHBOUR_CLOCKS.md).** On the two undisturbed releases, a sharp three-level clock with discrete rational strength settings can detect a difference in ratios **with certainty after finitely many settings on every predicted change**. It needs no common rate across releases. There is no finite verdict in favour of a repeat from continued agreement. The same obstruction is stronger on the [four-interval comparison](FOUR_INTERVALS.md), where it runs in both directions.

[Reader](digits.py) · [Preparations](COMMON_RATES.md) · [Free sector hypothesis](MISSED_TURNS.md)

## One stop on each of two fresh copies per setting

Use bounded Level 202, opening 1477, placement zero, stock one. Clear 8192 each at 732 and 2124 together. On fresh copies release one grant at 3142 or 5873. At W = 4947 take $T$ between credits 230 and 231 and $U$ between 231 and 233. Alternatively at W = 4726 use 279, 280 and 282. The signed history and arriving packets at W repeat across releases within each priority. With the [order comparisons at 4720 and 4505](NEIGHBOUR_CLOCKS.md#a-ratio-on-two-other-observers-clocks) and a positive affine comparison of W with 4720 on each copy,

$$
 (T/U)_{3142} / (T/U)_{5873} > 155/111.
$$

There is also a [comparison at 4300](NEIGHBOUR_CLOCKS.md#a-test-that-can-change-clock-weights-between-releases) allowing 4720 to change its radial weights freely. On 3892 and 3894 take T from 373 to 374 and U from 371 to 373. Their order is reversed here. The full delivered inputs repeat again and the predicted factor is greater than $13/4$.

Test the consequence that these ratios differ. The local timing alternative assigns the same ratio to the same delivered inputs. A difference alone does not establish the numerical lower bound.

Assume the [free three-level realization](MISSED_TURNS.md#from-certain-sector-readings-to-integer-constraints) at W, with certain native sectors on fresh copies stopped at each receipt. The Hamiltonian, sector detector and durations are reproducible within a release. In thirds of the shortest ray period all single gaps have the same residue $b=1$ or $2$ modulo three. In particular $T,U$ are positive integers congruent to $b,2b$. The two releases can differ even in $b$. Each of these witnesses receives five new credits, so there are three distinct certain sectors and a return as required by the free-clock argument. Assume also that multiplying the generator by a prescribed positive rational leaves the payments and elapsed times intact. No copy needs to store a phase from another one.

Start with $p=3,r=2$. Thus $T-rU$ is divisible by $p$. Prepare the known sector at the first mark, gate T at strength $1/p$ and U at strength $1-r/p$. Apply each strength on its own interval in chronological order. Switch at the middle mark with no readout or reset. The total exposure is

$$
 U+(T-rU)/p.
$$

It is integral, so a definite sector results. Read its change $d$ in native sector steps modulo three relative to unscaled U alone, two advances from the prepared sector. Thus $(T-rU)/p\equiv bd\pmod 3$. Put

$$
 r'=r+p(2d\bmod 3).
$$

Then $T-r'U$ is divisible by $3p$ since $U\equiv2b$. This determines the next ternary digit of $T/U$ in modular arithmetic. All strengths are in $(0,1)$ since $0<r<p$. If the two copies give different $r'$, stop. Otherwise use $(3p,r')$ and repeat on fresh copies.

Equal ratios give equal digits forever, since each denominator is invertible modulo every power of three. For unequal ratios on releases $h,k$ the nonzero integer
$D=T_hU_k-T_kU_h$ is divisible by $p$ while the prior digits match. The first discrepancy occurs exactly at $p=3^{v_3(D)}$, the highest power of three dividing $D$. An independent bound $|D|\le M$ would therefore settle even a repeat by testing through the largest such power at most $M$. Without a bound the exact rational controls may require unbounded precision. A noisy detector would need a separate error analysis.

## Why no finite agreement settles a repeat

For every integer $m\ge3$ price all seven stations 5170, 4720, 4509, 4505, 4947, 4726 and 4300 by $N_0+3mN_{100}$, where $N_k$ counts original receipts through contact radius $k$. The 520 paths have at most seven new receipts per station. Radius 100 covers the patch here. Consecutive positions in a path increase the common term by $3m$ while the local corrections range from one to seven. Hence even simultaneous strict order holds on all seven books. Every local gap between new receipts costs one modulo three. A free Fourier clock advancing one sector per unit realizes the sectors.

For $m=4$ the reader obtains these values in period-thirds. The last column compares the two modular readings.

| W | First release $(T,U)$ | Second release $(T,U)$ | Residues modulo nine |
|---|---|---|---|
| 4947 | 3142 (2449, 146) | 5873 (265, 1010) | 5 and 2 |
| 4726 | 3142 (2545, 50) | 5873 (361, 914) | 5 and 2 |
| 4300 | 3892 (1273, 50) | 3894 (169, 602) | 8 and 2 |

All three examples separate with a single strength $1/3$ across both adjacent intervals, without switching at the middle receipt. Taking $m$ divisible by any prescribed power of three makes arbitrarily many initial digits agree. The strict ratio bound persists. More generally, start with **any** sharp clock assignment repeating the ratio at W on the two releases. Keep its Hamiltonian and detector. In its own period-thirds add $3m$ times the number of intervening original receipts to each local gap, always counting the closing receipt and excluding the opening one. These additions preserve every unscaled sector. Choose comparison units by the permitted new gain at W per copy. Price the other stations as above. On each copy the corrections from the original W gaps are fixed and finite, so the common term dominates them for all sufficiently large $m$ after aligning origins. This gives alternatives obeying the ratio prediction and arbitrarily close phase readings at W as proved below. This argument probes W alone and assumes no radial form there.

## Both signs can look alike at 4720

Return to the original A = 5170 and B = 4720 comparison only. Use the two families of [FOUR_INTERVALS](FOUR_INTERVALS.md#what-is-held-fixed), with a fixed profile across releases, a new translation per release, all 520 strict orders and optionally all [43 stronger comparisons](RELAY_PAIR.md). The common family has identical nonnegative ball coefficients up to fixed relative gain. In the separate family B stops by radius thirteen and A can be unrestricted. Their four-P signs are opposite. Requiring the extra radial comparison with 4509 already excludes the short B profile.

For each station form the matrix with one row per distinct consecutive local gap **from the first new receipt onward** and columns $N_0,\ldots,N_{100}$. The [reader](digits.py) checks that columns after 21 repeat column 21. At A the 63 rows have rank 14, with the first 14 columns independent. At B the 87 rows have rank 13, with the first 13 independent. Thus every proposed duration vector on these gaps has an exact **signed** representation through radius thirteen. The difference in absolute readings at the first receipt is absorbed by the free translation.

* From common to separate, take such signed representatives $V_A,V_B$. Let $J=\sum_{k=0}^{13}N_k$, $U_A=J+200N_{10}$ and $U_B=J+100(N_7+N_9)$. This pair has minimum finite translation width 234 and minimum slack 743 in the 43 inequalities written as $4P-3Q$ or $27Q-37P$. Add $m\tau U_i$ to each $V_i$, where $\tau$ is B's ray period in comparison units. All coefficients become positive for sufficiently large integral $m$. The strict orders persist by adding feasible translations. Every change at B is a whole number of its periods.
* From separate to common, add $m\tau N_{21}$ to B's original profile and use the resulting shape at both stations at equal gain. The pair $N_{21},N_{21}$ has minimum finite width 12 and minimum slack zero on the 43. Thus the positive width dominates any fixed offset obstruction for large $m$, and the original 43 bounds at B persist when imposed. Every B sector again survives unchanged.

These two directions cover every fit with a **B-only** sharp clock, in either orientation. Without a sharp clock one can take any positive $\tau$. No preservation of A phases is required here. Even probing **both** stations cannot give a universal classifier. Start from the concrete common profile $N_0+3N_{21}/2$ on each. Every gap is one modulo three because each $N_{21}$ increment is even. With period three at both stations the first construction works simultaneously at A and B for every $m\ge10$. Both the base and all these alternatives satisfy all 43 stronger comparisons. The measurements exclude the time before the first new receipt, externally timed subintervals and time differences between stations.

## Finite decisions, including adaptive procedures

In each direction just constructed the probed gaps change by $m$ times fixed increments. Consider a protocol with any finite number of operations along each stopped branch. Allow arbitrary finite-dimensional coherent probes, stored phases, concatenation, ancillas and feedback. Require that, conditional on past outcomes and the controls, dependence on the durations is only through finitely many free evolutions with constant generators over those gaps or their fixed multiples. Keep all other operations and classical records fixed. In particular there is no elapsed-time side channel. If a reference arm makes absolute phases observable include the absolute eigenfrequencies.

On any finite set of branches the extra phases are $2\pi m\alpha_j$ for a finite list of real numbers $\alpha_j$. There are arbitrarily large integers $m$ making all products arbitrarily close to integers. Partition the unit cube into equal small boxes and subtract two multiples with fractional parts in the same box. If the resulting positive integers stay bounded as boxes shrink, one is an exact common return and its multiples suffice. For rational strengths of the sharp clock used as a channel, a common denominator gives exact agreement since its ray period returns every energy component up to one scalar.

Each branch probability is continuous in these phases by composition of the finite matrices and taking the trace of the **unnormalized** output. This includes destructive interference. Zeros can lift, but a strictly positive probability stays positive nearby.

* With countably many choices and finite or countable outcomes at each step, the stopped words are countable. If a decision has unconditional probability greater than half, a finite set of its words already exceeds half. Some opposite instance therefore produces the same decision with probability greater than half. No such procedure succeeds with probability greater than half on **each** instance, even allowing unbounded stopping times. Use a repeat as the starting point at W or a common fit at B.
* Even for continuous classical randomization, a zero-error finite declaration is impossible in each direction where the construction starts. Assume an independent random seed, finite or countable recorded outcomes per step and measurable probabilities for each stopped word given the seed, including its decision. Positive success probability implies one word has positive probability on a positive-measure set of seeds. For each such seed recurrence on that word gives positive probability for some opposing integer $m$. These sets are measurable and there are only countably many $m$, so one fixed opponent gives that word positive integrated probability. This argument gives no quantitative confidence limit for continuous randomization.

At W this forbids certifying a repeat and allows the certain detection of a difference above. At B alone it forbids either conclusive sign from the phase experiments on the two stated families. Exact probability oracles, infinitely many completed readings and independently calibrated bounds on missed turns fall outside these statements.

## A fixed binary return that can test the size

The [three binary averages](SPLIT_SCAN.md) give a quantitative test on the same free clock with continuous randomized strength. A different physical input suffices with **one fixed preparation and one fixed binary readout**. Suppose their probability on a fresh gate of duration $t$ is

$$
 F(t)=a+b e^{-\kappa t},\qquad b\ne0,\quad\kappa>0.
$$

For instance the population of a prepared excited qubit under constant-rate relaxation obeys $\dot p=-\kappa(p-p_\infty)$. Fixed readout errors affine in population preserve this form. Require the constants to repeat between gates on the same release, undisturbed timings and reproducible preparation even when starting at the middle mark. Use zero delay, T alone, U alone and both together without an intervening readout. Then

$$
 \frac{F(T)-F(T+U)}{F(0)-F(U)}=e^{-\kappa T},\qquad
 \frac{F(U)-F(T+U)}{F(0)-F(T)}=e^{-\kappa U}.
$$

The negative logarithms give the two durations up to their common gain. Thus the [4% test at 4947 and 4726 or the 14% test at 4300](NEIGHBOUR_CLOCKS.md) applies with rate and contrast allowed to change between releases. At B the same formula on P and Q tests the four-P sign if $\kappa$ stays common across releases. Propagate simultaneous probability intervals through the ratios and logs, withholding a decision near zero denominators or unresolved returns. No uniform sample bound follows.

As a control split U at its intervening credit and infer the contraction over T again using just the part of U adjacent to T. Disagreement falsifies the response model. Agreement alone leaves its time calibration open. Relaxation per credit would also compose and would predict a repeated ratio. The [reader](digits.py) checks the cancellation on synthetic rational probabilities only. None of the sector controls, a freely evolving probe or a relaxation rate per unit duration is established by the posted books.

### A check that tolerates unknown Hamiltonian rotation

With four fixed qubit preparations and four binary readouts, form the real $4\times4$ probability table $M(t)=F\Lambda(t)R$. Columns of R represent the preparations, rows of F the effects and $\Lambda$ the channel on Hermitian matrices. Require $\det M(0)\ne0$. A time-local generator with constant negative **superoperator trace** $-\kappa$ gives by the determinant derivative

$$
 \det M(t)/\det M(0)=\det\Lambda(t)=e^{-\kappa t}.
$$

A commutator generator contributes zero trace even with time-dependent Hamiltonian. For example isotropic depolarization at rate $\gamma$ on the three Bloch components contributes $-3\gamma$. Thus the same log test works without calibrated preparation or readout axes. If X then Y are successive gates and their measured channels compose undisturbed, $M(X)M(X+Y)^{-1}M(Y)=M(0)$ by cancellation. This checks more than the determinant. Unresolved mixtures of channels or durations can invalidate the calibration even when each trial has the same generator trace.

Run **python3 -IBS digits.py** for the examples, exact ranks, translation margins and bounds. See [neighbour_clocks.py](neighbour_clocks.py) for the underlying order and matched-input checks.
