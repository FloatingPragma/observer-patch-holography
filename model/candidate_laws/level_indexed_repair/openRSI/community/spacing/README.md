# Three independent signs without a new draw

**2a · [Stream preparation](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/README.md) · [Earlier forecast](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/forecast/README.md) · [Exact replay](check.py)**

On positive L, let the four U outlets report their first receipts on each prepared detector copy. Multiply their signs to obtain Z. Observer 0 counts incoming payments from 7. The [ordinary comparison](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/forecast/README.md) never sees a positive two receipts after a positive. Can the same continuing source give the independent probability $1/4$ without selecting favourable outcomes?

**Yes for three reports.** Pick the starting receipt as in the original experiment. Keep **all** 524,288 starts from 513 onwards with equal weight. Take the next two readings after gaps of 303 and 305 receipts. Then continue with 303. The four archived tapes give these exact counts, including for the reversed spacing 305, 303, 305.

| Event | Recorded | Independent predictions |
|---|---:|---:|
| First positive | 131,072 | 131,072 |
| First and second positive | 32,768 | 32,768 |
| First and third positive | 32,768 | 32,768 |
| Three positives | 8,192 | 8,192 |
| Four positives | **0** | **2,048** |

Every three-sign string has its independent count on both successive triples. For example, after each of the four possible first pairs the third sign is positive exactly one quarter of the time. After three positives the next sign is **always negative**. The gap from first to third is the shortest possible for three independent signs. No four predetermined offsets on this counter give the independent four-sign distribution.

**Scope.** Use the Level 2 and bounded Level 202 releases with both priority settings. The reader checks the source tapes through the actual extra 913 receipts, and reconstructs the detector table from the 192 paid releases. The laboratory supplies the choice of gaps, decoder, copies, and equal counting over starting marks. These are overlapping comparisons with a supplied detector conversion. They do not show that outcomes are chosen independently at the next repair. The spacings were designed from the counter before this replay.

## Why three and why these gaps?

Let $s$ be the phase from the [matched payment prefixes](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/read.py), modulo $N=2^{19}$. It advances by the odd number $h=487483$ on each receipt from 7 and visits each residue once in a period. The positive-L table reads positive exactly on

* even $s$ with $64\le s\bmod256<128$,
* odd $s$ with $32768\le s\bmod131072<65536$.

Take any two readings with phase difference $d$. For odd $d$ one tests a low interval and one tests a high interval. Conditional on the low eight bits of the first phase, the high interval is occupied exactly one quarter of the time, even with carries. Both positives therefore have probability $1/16$.

For even $d$, write $r_a$ for distance from $d$ to the nearest multiple of $4a$, and $l_a=(a-r_a)_+$. The joint positive probability is
$$
 \frac18\left(\frac{l_{64}}{64}+\frac{l_{32768}}{32768}\right).
$$
Each overlap length is even, so restricting to the appropriate parity really halves it. Independence requires $512l_{64}+l_{32768}=16384$. If $l_{32768}>0$ then $r_{32768}$ must be divisible by 512, which gives $l_{64}=64$ and is impossible. Thus
$$
 d\bmod 256\in\{32,224\},\qquad 32768\le d\bmod131072\le98304.
$$
In particular both high tests can never be positive in such a pair. Over even receipt spacings $g>0$, the first with $d=gh$ meeting both conditions is 608. Its residues are 32 and 35,872. The code exhausts every even residue and checks the first spacing. At the equal half gap 304 the adjacent positive pair count is 49,152.

Among any three offsets some two have equal parity. This proves the lower bound on total span. At span 608 split into two odd gaps, every pair is independent. When the first phase is even the two low intervals overlap with conditional probability $1/8$ and the middle high test is positive on one quarter of those starts. When the first phase is odd the outer two high intervals miss. The total triple probability is $1/64$. Together with the single and pair probabilities this fixes the eight cells. The 303 and 305 choice also minimizes the longer gap.

For four independent signs, three offsets cannot have the same parity. Three low residues cannot have all pairwise differences equal to $\pm32$ modulo 256. That leaves two offsets of each parity, and whichever parity starts high, the two high tests miss. So four positives are impossible if all six pairs are independent. This rules out the four-sign distribution even for unequal gaps. The argument concerns fixed offsets independent of the starting phase.

## How much additional randomness would suffice?

A different experiment asks for $1/4$ conditional on **every exact previous phase**. Suppose each mark adds an independent sample from one fixed distribution of phase increments, with no dependence on the previous phase. This requires at least four bits of Shannon entropy per increment, even if one only demands the property after two such steps.

Indeed, split the positive indicator into its even and odd parts. For each part the discrete Fourier sum over its period is a translated geometric sum. The even part on period 256 consists of 32 terms spaced by two. Away from the constant and parity frequencies it is nonzero precisely at indices not divisible by four. These are the characters of orders 256 and 128. The odd part on period 131,072 consists of 16,384 terms spaced by two and similarly selects orders 131,072 and 65,536. Their parity terms cancel and the other orders are disjoint.

A constant shifted mean requires the increment's Fourier coefficients to vanish at all four orders. The same follows if the shifted mean after two independent identical increments is constant, since the coefficients then enter squared. Equivalently the distribution modulo 256 is invariant by adding 64 and that modulo 131,072 by adding 32,768. This follows by Fourier inversion since the surviving indices in each projection are multiples of four.

Each residue modulo 256 has mass at most $1/4$. Each residue modulo 131,072 has three other equally likely translates inside the same residue modulo 256. Thus each individual increment has mass at most $1/16$, giving the entropy bound. It is attained by the sixteen equally likely increments
$$
 64i+32768j,\qquad i,j\in\{0,1,2,3\}.
$$
Since $h$ is odd, every increment can also be expressed as a positive number of receipt steps modulo $N$. This is a counting result, with no assertion that all those waits were recorded.

If only a two-step guarantee is wanted and the increment laws may alternate, draw just the first summand at one mark and the second at the next, independently. Every two consecutive draws then suffice with two bits per mark. This does not condition on seeing the intervening outcome. In both randomized versions the fresh choices are inputs. They are absent from the fixed spacing experiment above.

Run `python3 -IBS check.py` here. The supplied draw comparison checks the two projection symmetries by integer counts. The fixed spacing test uses no new source run.
