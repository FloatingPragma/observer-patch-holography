# Every Hinge home can recover a local count from two unnumbered windows

[Predictions](GAP_PLAN.md) · [Reader](gap.py) · [Replays](gap_trial.py) · [Digests](gap.json) · [Tests](test_gap.py)

**On any sphere settled by the [Hinge rule](../law.py), one home can recover the difference between two local packet positions, even with one damaged sum.** This uses the free integer wave. The receiver can begin anywhere, without a launch label, a shared parity, a quiet patch or another station. The [earlier clock](README.md) uses six intact triples on the smallest screen and allows an unlimited gap. Here the number of bits depends on a chosen upper bound on the gap. The final law remains open.

## 1 and 2a · What the receiver needs

Choose $b\ge7$. Sum the three incoming words in each complete local triple at fixed unit gain. Keep the low $b$ bits. Supply two windows from the same home in the same release.

* The first window contains $2b$ consecutive sums intact.
* The second contains sixteen consecutive sums. One entry may have any replacement value. The starting offset $d$ from the first window satisfies $0\le d<2^{b-6}$.
* The reader recovers $d$ uniquely. It rejects two changed residues. A missing slot with unknown position, damage to the first window or a later interruption of the free wave is outside the guarantee.

For example, at eleven bits the first window has 22 sums and offsets through 31 are allowed. The answer counts advances of the observer's own record. No scheduler or true offset enters the calculation.

## Predict the low bits

Write $U$ for the [integer step](../law.py) on words. Modulo two the home reflection sends each word back along its own lane, and a second step returns it. Thus $U^2=I+2K$ for an integer matrix $K$. With $E$ the shift by one arrival and $M$ the raw local sum,

$$
(E^2-I)^b M=0\pmod{2^b}.
$$

Predict one parity from its previous $b$ entries by the binomial expansion and do the same for the other. The reader needs no meaning for the parity labels. The recurrence works backwards too. Powers of $U$ are invertible modulo these powers of two. Repeated squaring gives $U^{2^b}=I\bmod 2^b$. A fixed bit width really does have aliases.

## Why shorter offsets cannot agree

Use the [signed delivery matrix](FIELD.md) $A$ only in the proof. At launch $M_0=3q$ for home count $q$ and $M_1=AM_0$. Each triangular home starts at three. Only sides of the corner tree can be reversed and each at most once. A tree cannot contain all three sides of the triangle. Thus $3\le q\le5$. At each home $M_0$ has at most two factors of two. Also $M_1/3$ is a signed sum of three integers between three and five. It cannot vanish since $3+3>5$, and its magnitude is at most fifteen. So $M_1$ has at most three factors of two.

The recurrence $M_{t+2}=2AM_{t+1}+9M_t$ and the launch equation give the reflection identity

$$
M_{-t}=(-9)^{-t}M_t.
$$

Indeed $M_{-1}=-M_1/9$ and substitution proves the remaining cases. Negative indices just extend a recurrence modulo $2^b$, where nine is invertible. No observer has to read a time before launch.

Compare any two shifts with positive difference $p$. Write $Z_t=M_{t+p}-M_t$ at the chosen home. We show that **unless $2^{b-6}$ divides $p$**, every sixteen consecutive entries of $Z$ have at least four nonzero residues.

**Even $p$.** Write $r$ for the exponent of two in $p$, so $1\le r\le b-7$. Both parities have some entry of $Z$ nonzero modulo $2^{r+7}$. Otherwise one parity would have period $p$ at this precision. For that parity choose $i=0$ or $1$. Periodicity gives $M_{i+p}=M_i$ and $M_{-i-p}=M_{-i}$. Reflection would imply

$$
(9^p-1)M_i=0\pmod{2^{r+7}}.
$$

But $9^p-1$ has exactly $r+3$ factors of two. For an odd power the geometric sum is odd, and each doubling adds one factor since the power is one modulo eight. Even with the factors in $M_i$ the total is at most $r+6$.

By repeated squaring $U^p-I$ is divisible by $2^r$. On each parity let $s$ be the minimum exponent in $Z$ over the whole sequence. Thus $r\le s\le r+6$. Divide by $2^s$ and reduce modulo two. The resulting nonzero binary sequence is killed by $(F-I)^7$, where $F=E^2$, because each further difference contributes a factor two. Over the binary field $(F-I)^7=I+F+\cdots+F^7$. Every block of eight has even weight and the sequence repeats with period dividing eight. Every such block therefore contains at least two ones. The two parities contribute at least four differences.

**Odd $p$.** If all $Z$ vanished modulo sixteen, reflection at zero would give $(9^p+1)M_0=0$ modulo sixteen. The two factors together contain at most three factors of two. So some $Z$ survives. Modulo two the original sums are constant on each parity. If those constants differ, every entry of $Z$ is odd. Otherwise $Z$ is everywhere even. Choose a parity with minimum exponent $s=1$ or $2$ or $3$. After division by $2^s$ and reduction modulo two its nonzero binary sequence is killed by $(F-I)^3=I+F+F^2+F^3$. Every four-position block on this parity has at least two ones. This again gives at least four differences in sixteen consecutive positions.

## Decoding and limits

Keep only shifts whose predictions differ in at most one place from the second window. The distance bound proves uniqueness and rejection of two changed residues in the stated range. For a longer horizon the [reader](gap.py) can work one bit at a time. At precision $k$ keep possible shifts modulo $2^k$. Each retained shift gives two lifts for the next bit. The proof above places every surviving shift in one class modulo $2^{k-6}$, so at most 64 survive at each step. For a distant index use the Newton expansion on each parity, with the first $k$ forward differences as coefficients of $\binom{j}{i}$ for orders $0\le i<k$. The higher differences vanish at that precision. At the final width retain only a shift inside the promised horizon.

**The same property limits the clock as a source detector.** In $M_t$ the coefficient of $A^j$ for $j>0$ is divisible by $2^{j-1}$. This follows by induction from $M_1=AM_0$ and the factor two on the spatial term in the recurrence. The low $b$ bits therefore depend only on walks of length at most $b$ from the receiver, even at arbitrarily late positions. If settlement leaves the signs on those walks and their launch counts unchanged, no source outside that neighbourhood changes these residues at fixed local positions. The [signal test](RESIDUE.md) exploits exactly that separation. A source could still alter a different instrument, the settlement within that neighbourhood or which events observers compare.

**2b · Clock calibration is open.** The same ordered records admit different service delays in the [local protocol](../LOCAL_PROTOCOL.md). The [end-to-end comparison](README.md) also bounds the sustained disagreement of these counters on a fixed link. Better recovery of a counter alone cannot determine proper duration or a gravitational frequency shift. An independent comparison would need a source-dependent change of an instrument relative to these counts on matched events.

## Replay on complete spheres

Run `python -m model.candidate_laws.hinge.packet_clock.gap_trial` at the repository root. The [receipt](gap.json) gives one SHA-256 per opening, with words in [arrival order](BEARINGS.md#replay) before any truncation or damage. The first implementation settles corner by corner and sends word by word. A separate array repair and step agree at every arrival. Every home of each listed sphere participates.

| Openings | Levels | Home records | Later residues predicted | Correct with one error | Refusals with two errors |
|---|---|---:|---:|---:|---:|
| 14130230 and 14130231, extended | 0–4 | 13,640 | 512,600 | 13,640 | 13,640 |
| 14130233 and 14130234, reserved | 0–5 | 54,600 | 2,047,866 | 54,600 | 54,600 |

At eleven bits all clean reads also agreed. The smallest measured distance across the 32 candidate offsets was eleven in both groups. The proof guarantees four. These are counts of overlapping comparisons within 22 openings. The new comparison covers the homes that previously had [ambiguous readings](RESIDUE.md) with a different measurement using both parities.

Root 0 and ordinary priority apply except on 14130234, with root 7 and reversed priority. Seed 14130235 shuffles the homes, skips 1 through 24 triples and chooses disjoint offsets 22 through 31 and the substitutions. Each home supplies 72 triples for the interval test. Both reserved Level 0 openings continue to 160. All forty homes repeat their first 32 residues at offset 128 with seven bits. The [longer check](test_gap.py) also compares the lifted reader with literal home-by-home steps at home 0 on 14130233 at Level 0, up to a gap of 2,047.
