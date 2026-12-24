# Can a home recover its place after losing records?

On every settled [Hinge](../README.md) sphere [two windows of local sums](GAP.md) recover a bounded count even with one damaged entry. On a prepared patch [one receiver measures a bearing](BEARINGS.md). All nineteen local frames agree on the new releases. The ordinary signal [spoils the late phase comparison](INTERLEAVE.md), but [the low bits still carry a count](RESIDUE.md). Proper duration per count remains open.

[The locations of two failed votes](SYNDROME.md) survive one missing home on any corner tree. [Two later readings](SYNDROME.md#2a-and-2b--five-erased-homes-or-two-wrong-home-reports) protect the same locations against five missing homes or two wrong reports. The preparation matters. Four failures can leave different histories with identical packets. The standard closed surface code on these same sides has no logical qubit.

On larger screens, [two separate groups read the same pulse](FIELD.md) by its spatial spread and by its phases. A home can also [read a range](RANGE.md) on a prepared line. In a [nineteen-station survey](SURVEY.md) equal readings force a plane under a static Euclidean interpretation in at most three dimensions. [Any three of six listeners](SURVEY_PANELS.md) recover the nineteen source weights. The [moving detector test](MOTION.md) separates recovery of a message from concentration of the pulse. [Six stations](ERASURE.md) reconstruct each of four missing counts. [Three individual homes](COLLAR.md) classify the same eight releases from their own packets. On the [opposing probes](../../hinge_return/BEAM.md) all twenty settings give the same Hinge contrast. The [route](beam.json) and [hidden reversal](beam_blind.json) records here are the Hinge control. The [two-instrument control](rates.json) keeps both Hinge rates unchanged on [the same preparations](../../hinge_return/RATES.md) that change Hinge Return. [The mode count](FIELD_MODES.md) bounds what can move away from the twelve corners.

[Hinge](../README.md) · [Plan and revisions](PLAN.md) · [Receipts](receipts.json) · [Replay](replay.py) · [Tests](test_clock.py) · [Source and propagation](PROPAGATION.md)

**On Hinge's 20-home screen, a home can count the advances between two unnumbered windows of six incoming triplets each.** It uses the integers as received. The reader needs neither the intervening packets nor their number. The same records support a classical error-correcting code. Both results concern the uninterrupted free wave of this candidate. The final law remains open.

**2a · OPH-09.** A triplet takes one ordinary arrival from each of three named neighbours in local order. A window must be intact, and use the same lane order throughout. The result gives differences of local triplet numbers. It supplies no duration per triplet. For example, home 6 reads 4, 5, 6 in the three windows of the 321 archive and 5, 6, 7 in the 881 archive. The offset depends on the opening and the home.

**1 · Protection.** Loss here means damage to a copy of the local journal *after* delivery. Holding back a packet in the running law can stall the next send. The code neither fixes that stall nor protects a particle.

## Why the same four sequences suffice

Put $x_t$ equal to the three raw words at arrival $t$. Separate their sum and any two independent lane differences. Take odd and even positions separately, starting at 1 and 2. Each scalar sequence is a sum of two terms. Each term obeys $u_{j+2}=g u_{j+1}-81u_j$ with $g=14$ or $-6$. Up to a constant for each term its first two values are

| Component | First | Second |
|---|---:|---:|
| Odd sum | 1 | $g+9$ |
| Odd difference | 1 | $g-9$ |
| Even sum | $g/2$ | $g^2/2-81$ |
| Even difference | 1 | $g$ |

To see this use [the two bands](../PHASE_READOUT.md) and its notation. The signed incoming matrix $A$ satisfies $(A^2+I)(A^2+6I)=0$. This is checked separately from the reader using every home's first signs. In fact changing a settled opening on this sphere only conjugates $A$ by home signs. The ratio of two sign assignments has product one around every corner. The facial cycles generate the cycle space on the sphere, so multiplying the ratios along a path from one fixed home gives a well-defined sign at its endpoint.

On a launch in band $-A^2=rI$, the normalized operator $U$ obeys $(U^2+U^{-2})E=(2-4r/9)E$. Multiplying the arriving vectors back by $3^t$ gives the recurrence with $g=18-4r$. The even sum follows by taking the mean at triplet two. The even differences vanish at launch. For the odd sequence, $U^{-1}E=UE-2E A/3$ by the opposite signs on a link and the home reflection. Thus at normalized index $-1$ the mean has the opposite sign to that at 1 and each difference has the same sign. Substitute in the recurrence at 1. Negative indices here are an algebraic device. They are never measured.

## Which records can be repaired?

For a given row of the table the two basis sequences have different powers of three dividing their entries. In the 14 sequence all entries are units modulo three. In the $-6$ sequence the exponent starts at one for the even sum and zero otherwise. Then it rises by one at every step. This follows for the first two entries by inspection. At the next step the term $-6u_{j+1}$ has strictly smaller exponent than $-81u_j$. The ratio of the two sequences therefore differs at any two positions. Each two-by-two interpolation matrix is invertible.

Apply this to the sum and the two differences. Any two *known* positions in one parity recover the entire parity sequence. On four slots the unrestricted linear family over the rationals is a classical $[4,2,3]$ maximum distance separable code in triplet symbols. Two distinct books agree in at most one position. Setting one position to zero and a second to a nonzero vector attains distance three. Actual whole-law books form a subset. [The decoder](code.py) interpolates pairs exactly and rejects nonintegral candidates. It corrects either two flagged erasures or one arbitrary damaged triplet per parity in the first eight arrivals. A second unflagged error can defeat it. Two disjoint pairs can read the same classical data. This does not give two copies of an unknown quantum state.

For one **unmarked deletion** the decoder tries all eight places for the gap and requires an exact match everywhere else. Uniqueness here is an empirical result for the specified books. Keep every possible answer if the test ties.

## A counter without slot numbers

Write $\nu$ for the least exponent of three dividing the nonzero entries of a tuple. Consider three triplets two positions apart, $a,b,c$. Put $D=c-14b+81a$. This cancels the 14 sequence and returns $-20$ times the middle contribution from the $-6$ sequence. Measure $\nu$ on the sum and differences of $D$. Each nonzero component advances by one power of three on shifting by two positions, by the table above. This also holds with rational coefficients by subtracting the exponent of the denominator. The minimum advances by one.

**The missing frequency.** Zero $D$ means the $-6$ term vanishes on that whole parity at that home. The sum and differences separate the three coordinates and none of their basis sequences has a zero. For this case use

$$
Q(a,b)=bb^T-7(ab^T+ba^T)+81aa^T.
$$

Substitution gives $Q(b,14b-81a)=81Q(a,b)$. Its diagonal is $(b_i-7a_i)^2+32a_i^2$, hence it is nonzero unless both triplets vanish. Two consecutive zeros in that band would give an identically zero parity, impossible because the launch has positive counts and the first words are nonzero. Use $\lfloor\nu(Q)/4\rfloor$ instead. This too increases by one per shift of two.

Call the resulting integer $F_t$ on the three triplets starting at $t$. The six-triplet [reader](ordinal.py) returns $F_t+F_{t+1}$. On moving forward one triplet its change is $F_{t+2}-F_t=1$. The reader never needs to know which parity came first. Comparing two intact windows in one journal now counts advances even across an arbitrarily large gap in the retained records. This proof assumes exact integer packets, the specified launch and the two-band transport. It makes no claim about rounding, other screen sizes or interactions that change the wave.

## Why a shorter reading sometimes works

The four-triplet trial adds the exponents of $Q$ on its two staggered pairs. The following sufficient check uses each parity in the first eight triplets. Split its second and third vectors into the 14 and $-6$ contributions using the two recurrence filters. Their common factor 20 is a unit modulo three. Require exponents $f,f$ for the first band and $l,l+1$ for the second with $f\le l$. Require the first band's $Q$ exponent to exceed $f+l$ and the exponent of the unsplit initial pair to equal $f+l-1$.

The two recurrences keep $f$ constant and advance $l$ by one. The first band's $Q$ gains four powers per shift. The second band's terms have at least $2l+1$ powers. The least divisible mixed term in $Q$ is $-7$ times the symmetric product of the later first-band vector and the earlier second-band vector. Its exponent is exactly $f+l$. After factoring out these powers, a symmetric product of two nonzero vectors over the field of three elements is nonzero. Take a nonzero coordinate of the first vector. Its diagonal entry forces the corresponding coordinate of the second to vanish if the product is zero, and its row then forces all remaining coordinates to vanish. Thus this shorter reading works under the checked conditions. We keep its failures.

## Replays and limits

[Reference](../records/reference_20.json) SHA-256 `1ffb218c6877b35dd60648655722d49e1c806a2e623a2b831585a5435efc6112`. The two archive books use the published home labels. Each fresh setting uses homes 0 through 19 of the level-zero screen, the [literal kernel](../law.py), and the roots, priorities and seeds in the plan. Digests cover compact JSON arrays in home, arrival, lane order with decimal integers. The archive is retrospective. The two fresh sets each use 24 full releases of 128 triplets. Outcomes in a history overlap.

| Test | Archive, 40 homes across two openings | Reserved runs, 480 home books | Further runs, 480 home books |
|---|---:|---:|---:|
| Four-triplet certificates | 40 | 476 | Outside plan |
| Six-triplet spans before correction | 40 | 478 | Outside plan |
| Corrected six-triplet advances | 80 of 80 | 58,560 of 58,560 | 58,560 of 58,560 |
| Two flagged slots recovered | 480 | 5,760 | Outside plan |
| Single substitutions corrected | 320 | 3,840 | Outside plan |
| Deletion and position recovered | 320 | 3,840 | Outside plan |

In the reserved runs the shorter reader makes 126 wrong steps. The first six-triplet reader is silent on 246 windows. Home 2 on 14130019 with ordinary priority and home 0 on 14130021 with reversed priority lack the odd $-6$ contribution. Substituting 13 for 14 in the filter passes one of 960 initial parity checks. Substituting $-6$ passes none.

**2b · Delay control.** The [local replay](test_clock.py) runs the same opening twice. At home 0's third send it moves that home from first to last among the 20 sends. The number of service actions from the preceding local completion to that send changes from 58 to 77. The number from send to delivery on side zero changes from 25 to 6. Every home's send and arrival order and all delivered values remain identical. No reader of these records can identify that split. The counts are an external diagnostic of the scheduling alternatives. Measuring duration and separating travel from local handling requires another comparison.

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.replay
python -B -m pytest -q model/candidate_laws/hinge/packet_clock
~~~

## 2b · Can the recovered packet counts run at different rates?

There is a limit even if the receivers add a local mark at each delivery. Consider one fixed directed link in the [free packet protocol](../LOCAL_PROTOCOL.md), with arbitrary delays, a fixed tree and reliable ordered delivery on each lane. Let the emitter index a signal by the complete input triplet $k$ used to form its next word. Use $k=0$ for the launch. The listener writes down $r$, the number of complete local triplets just after that delivery. The receiver can count these by taking the smallest of its three lane lengths. The individual lane journals alone need not retain the order across lanes. The mark is an extra readout.

**The listener must record $k-1\le r\le k+1$.** The arriving word is number $k+1$ on this lane, giving the upper bound. To produce it, the emitter had to consume word $k$ from the listener. Before sending that word the listener already had $k-1$ complete triplets. This gives the lower bound. Thus for two signals on this link separated by $N$ emitter triplets,

$$
\left|\frac{r_2-r_1}{N}-1\right|\le\frac{2}{N}.
$$

No common origin, link speed or comparison of scheduler steps enters. This extends the queue bound to a comparison made at the ends. Even reordering all independent deliveries cannot sustain a nonunit limiting ratio between these particular counters. A physical frequency shift could still arise in rates of another instrument relative to these counts, a change of path, or a different coupling. Counting packet completions more accurately alone cannot establish one.

[Independent check](test_clock.py) follows all 60 directed links for 128 sends on the first reserved 20-home release under two shuffled service orders. At each delivery it reads only the three local lane lengths and matches the signal by lane order. It also checks each complete journal against the literal wave. The claim concerns the emitter's input index. A delayed local send may occur after further arrivals.
