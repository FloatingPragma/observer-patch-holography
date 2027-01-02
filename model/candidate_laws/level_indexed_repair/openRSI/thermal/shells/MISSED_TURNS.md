# Fifty-two full turns in a single receipt gap

**2a and 2b · [The 520 releases](COMMON_RATES.md).** Can a freely running three-level clock show the sectors of 4720's receipt dial and measure an interval proportional to the shared radial counts? Yes, but **at least 52 complete revolutions** of the clock ray must fit between credits 332 and 333 on release 3142. Equal gain raises this to **59**. These minima are sharp. They offer a local test with an independent upper bound on missed turns.

[Reader](missed_turns.py) · [Payment chains](common_rates.json.gz) · [Relative gain](RELATIVE_GAIN.md) · [Dial theorem](../../../../../../Lean/ObserverPatchHolography/PayRule/Clock.lean#L165)

Use bounded Level 202, seed 1477, stock one, placement zero. Clear 8192 each at 732 and 2124 together. Make a fresh single purchase per release. Require the strict affine receipt comparisons at 5170 and 4720 on all 520 releases. Use one shared nonincreasing nonnegative radial weight profile, a fixed positive relative gain $r$ at 5170 and free offsets. Keep the conversion from the weighted counts at 4720 to local clock duration fixed across releases.

Test a single autonomous three-dimensional clock **at 4720** with a fixed Hamiltonian and fixed sector detector. On fresh copies stopped at its receipts, ask for the native sector with certainty, from the clock alone. The receipt triggers a stop. Require free evolution between receipts without resets, interventions or extra memory. The initial ray at the first new receipt can be prepared at that sector. None of this is required of 5170.

In thirds of the clock ray's shortest return period, the sharp minima for P (credit 332 to 333) and Q (333 to 335) are

| Release | P | Q |
|---|---:|---:|
| 3142, arbitrary fixed gain | 157 | 113 |
| 3142, equal gain | 178 | 113 |
| 5873, either | 67 | 95 |

The [installed dial](../../../RULE.md) advances by one sector per credit. Its laps count those advances. The revolutions above belong to a proposed free realization between the receipts. The books alone do not show them.

## From certain sector readings to integer constraints

As in the [three-ray test](RETURN_SECTORS.md), three certain distinct outcomes in three dimensions occupy three orthogonal rays. A single orbit visits all three on 3142 and returns. Its support therefore has three distinct energies. The three visited unit vectors are columns of a unitary matrix in the energy basis. Every row has constant entry modulus and norm one. Hence each occupied energy has weight $1/3$.

The overlap at an orthogonal stop is a sum of three unit phases divided by three, so the relative phases are the three cube roots of unity. Tripling that lag returns the ray. There is a least period since the two energy differences relative to the lowest are commensurate. The three rays thus occupy the three distinct thirds of the orbit period. In particular **every** consecutive receipt gap has duration congruent to the same $b=1$ or $2$ modulo three in these units. This holds across releases because both detector and orbit generator are fixed. The order of the sectors fixes the orientation.

Write $w_i$ for the weight of an individual receipt at contact distance $i$ from 4720 and $e_i=w_i+w_{i+1}$. Every selected gap starts and ends at distance zero. Each outward step from $i$ to $i+1$ is paired in count with a return across those layers. Thus the gap costs $e_0+\sum_{i\ge1} n_i e_i$, where $n_i$ counts the outward crossings and no intermediate receipt is at 4720.

The [sample in the reader](missed_turns.py#L12) gives a triangular system. The first gap costs $e_0$. For each subsequent gap subtract $e_0$ and terms already known to be multiples of three. In order this leaves

$$
 e_1,e_2,e_3,e_4,e_5,2e_6,3e_6,e_7,e_8,e_9,Y=4e_{10}+e_{11}.
$$

All are multiples of three, including $e_6$ by subtraction. The [reach bound](RELATIVE_GAIN.md) requires positive weights through distance 14. Hence $e_1,\dots,e_9\ge3$, and $e_0\ge e_1$ gives $e_0\ge 3+b$. On 5873 the three individual gaps of P and Q have 21, 18, 11 outward crossings beyond the first, all from distances at most six. On 3142 the two Q gaps have 10 and 25. This proves the last row and the Q bounds.

## Why P on 3142 is longer

Let $E,H$ be the two [strict differences](RELATIVE_GAIN.md#two-releases-constrain-a-third) on 4716 and 5632. Also put $I=L(5636,6,1,6,2)$ and $J=L(5166,7,2,7,3)$. All four are positive. At equal gain the reader checks

$$
 67P\ge 52E+119e_0+3805e_9>67\cdot177.
$$

For arbitrary fixed gain suppose $P<157$. Its residue requires $P\le153+b$. Split into three cases.

* $Y\ge12$.
* $Y\le9$ and $e_1=3$.
* $Y\le9$ and $e_1\ge6$.

The seven integer certificates in [CERT](missed_turns.py#L28) cover these cases in groups of three, two and two. Each row gives a gain interval in thousandths and coefficients on

$$
 (E,I,J,H,e_0,e_9,-P,Y,e_1).
$$

The dot product is nonpositive on every uniform ball of radius 0 through 100, hence on their nonnegative sums. Check both endpoints by linearity in $r$, using the slope on an unbounded right interval. Yet replacing each entry with its applicable bound makes the dot product positive for both orientations. For example, on the first case through gain 1.118,

$$
 12E+2J+42e_0+1109e_9-29P+81Y \le 0
$$

has lower bound $42(3+b)+3327-29(153+b)+972\ge1$. This contradiction proves the P bound.

## Attainment and a binary measurement

For gain $111/100$ use the following weighted sum of cumulative ball counts at 4720. At 5170 use the same counts about its own centre times the relative gain.

$$
 (262N_0+122N_{10}+54N_{11}+32N_{12}+185N_{16})/262.
$$

For equal gain use $(14N_0+7N_{10}+3N_{16}+11N_{21})/14$. Both fit every strict receipt order and give the tabulated minima for their respective cases. All gaps at 4720 are 1 modulo three. The free Fourier clock with three equally spaced energies, advancing one sector per unit, realizes the required readings. As a control, $N_0+3N_{21}/2$ at both stations gives 1 modulo three even at 5170. It gives 214 on P of 3142. Sector observations permit that alternative as well.

The binary comparison in [RELATIVE_GAIN](RELATIVE_GAIN.md#a-local-transition-reading) can use this same three-level probe if the laboratory can scale its generator independently by the prescribed random factor during a chosen gap and read return to the prepared sector. No balanced two-level preparation is required. For the declared Fourier probe, with equal amplitudes on the three energy levels, the return probability at adjacent phase difference $x$ is $(3+4\cos x+2\cos 2x)/9$. More generally, for a pure preparation with energy weights $p_j$, return to that ray averaged over an independent exponential strength of mean one gives

$$
 \sum_j p_j^2+2\sum_{j<k}\frac{p_jp_k}{1+(n\omega_{jk} T)^2},
$$

where $n$ is the chosen multiplier, $T$ the duration and $\omega_{jk}$ the angular frequency difference. This follows by expanding the squared overlap and integrating each cosine. Every nonconstant term obeys the same two drop bounds, so the $12/25$ margins survive the sum and matched fluctuations. For the three-ray clock, a yes/no test for the starting sector already measures this return.

## A sharp prediction for one randomized comparison

Use fresh copies and require the scaling to leave both the paid path and its durations unchanged. Start at the known sector on credit 332. Gate the scaled evolution until 333 and ask whether the same sector returns. On this P of 3142, choose exponential strength with **mean $3/(2\pi\,157)$** relative to the proposed free generator. The three energy differences times one ray period, in radians, are nonzero integer multiples of $2\pi$. In increasing energy order the two consecutive gaps each use at least one such unit and the outer gap uses at least two. Thus, after multiplying the angles on P by the mean setting, the three positive magnitudes are at least $1,1,2$. With the equal energy weights already forced by the certain sector stops,

$$
 \Pr(\text{return to starting sector})\le
 \frac13+\frac4{9(1+1^2)}+\frac2{9(1+2^2)}=\frac35.
$$

The gain $111/100$ witness with the equally spaced Fourier clock attains this upper bound. Under the same scan an equally spaced clock advancing just one sector without extra turns gives more than 0.9999. This comparison needs the calibrated **ratio** of the applied strength to the free generator, no frequency in seconds. The choice of strength matters. With mean one, every qualifying free clock gives a return probability less than five parts per million above $1/3$.

The [formal dial result](../../../../../../Lean/ObserverPatchHolography/PayRule/Clock.lean#L199) makes the unscaled three-step flow the identity on observables. With whole-number multipliers alone, 42P and 30Q always return exactly. Scaling the generator continuously is a separate operation. Ordinary receipts supply no such setting, and the existing [mounted instrument](../../../DETECTOR.md) uses a different preparation. The finite lower bounds test an autonomous interpretation of the sector data. They establish neither that autonomy nor a proper-time conversion.

Run **python3 -IBS missed_turns.py** for the path counts, inequalities, controls and all three fits.

## A discrete test that stops on every fitting free clock

One can also compare P with Q using **only positive rational fractions** of the free generator, without knowing the energy gaps. On fresh 3142 copies start at credit 332, switch strengths at 333 and read the sector at 335. Assume the control changes only the generator by the specified scalar, leaving the path and durations fixed. Repeat with $j=1,2,\ldots$ using

$$
 s_P=2/3^j,\qquad s_Q=1-1/3^j .
$$

Compare the terminal sector with the one reached by running only the unscaled Q from the same starting sector. This reference is known from the two native sector advances. A clock accumulating exactly one third-period per gap has $P=1,Q=2$ in these units and gives that reference with certainty every time.

For a fitting free clock let $D=2P-Q$. Then $D$ is a multiple of three in either orientation. The [interval inequality](RELATIVE_GAIN.md) and $P\ge157$ imply $D>2P/3$, hence $D\ge105$. Since the scaled generators commute, the resulting exposure is

$$
 s_P P+s_Q Q=Q+D/3^j .
$$

Write $D=3^k u$ with $u$ indivisible by three. Every setting before $k$ gives precisely the reference sector. **Setting $k$ gives a different sector with certainty.** Stop there. For the three fits in the reader the first changes are at 1, 5 and 2 respectively. If an independent measurement gives $D\le M$, at most $\lfloor\log_3 M\rfloor$ settings suffice. Without such a bound, continuing agreement gives no finite verdict for the one-step account. The result assumes exact controls and certain sector readings.

## Why no fixed finite menu works uniformly

In fact the order and sector constraints allow the entire family
$$
 T_m=N_0+\tfrac32mN_{21},\qquad m=1,2,\ldots
$$
at **both** stations with equal gains. The reader verifies the fit for $m=1$. The least finite offset-window width for $N_{21}$ alone is 12. Adding any nonnegative multiple preserves every strict order, since offsets can be added as well. In each local gap the increment of $N_0$ is one and that of $N_{21}$ is even. With the equally spaced three-level generator, each gap thus gives one sector step plus an integer multiple of $m$ full turns.

Consider phase probes that see only these gaps from the first new receipt onward, using a constant strength per gap and a common starting sector on each copy. For any finite menu of rational strengths choose $m$ divisible by all denominators. Every scaled evolution then agrees up to scalar phase with the one-step clock. For the scan above, arbitrarily many initial settings can therefore agree exactly.

For any finite list of real strengths there are positive integers $m$ making every product of $m$ and a strength arbitrarily close to an integer. Partition the unit cube in that many dimensions into small equal boxes and subtract two multiples of the list with fractional parts in the same box. The panel has finitely many gaps, so all the corresponding sector probabilities approach the one-step probabilities simultaneously. For a fixed probability distribution on countably many such finite tests, keep a finite subset of mass arbitrarily near one and bound the remaining error by the omitted mass. **No such mixture has a positive uniform separation** on this unbounded family. The exponential scan uses a continuous setting distribution. The discrete test above trades a preset stopping bound for a certain change on each individual fitting clock.
