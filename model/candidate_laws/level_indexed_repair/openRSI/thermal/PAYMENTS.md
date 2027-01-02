# One question at 10 separates 2,080 reports

**2a and 2b · bounded Level 202, opening 1486.** Give one unit to 10 after each clearance. At 10 ask whether the **first new payment goes to 23**. The first 242 answers identify every possible cleared door report on the eight-site apparatus. The first 241 can leave two possibilities. Even reporting the full first door instead of one bit does not shorten the worst case with this command.

A different question tests a clock. On two preparations 10 pays **3** first on exactly 483 of 1,040 commands. Yet 10 sees consecutive hits **86** times in one cycle and **88** in the other. This excludes a common exact stationary correlation sampled at two different fixed rates. The sample number here counts admissions. On the issue count the same first-to-3 indicator recurs every third issue in both preparations. A finite precision caveat below is important.

[Native books](cycles.json.gz) · [Reader](books.py) · [Dimension checks](sharp.py) · [Thermal theorem](README.md) · [Earlier adaptive reader](../phase_marks/DOORS.md)

## What was measured

From [the two-reading panel](../clock/returns/MENU.md) choose shift 0, route 0, commands 0 and 1, thresholds 113 and 118. Clear the first preparation as in the [funding comparison](../../experiments/tidal_shape/registration/sky/VOLTAGE.md). Use both intake priorities. On fresh copies run each of two programs. Always clear after each admission.

| Program | Admission each time | Measured commands on each copy | Issue count at 10 per cycle |
|---|---|---:|---:|
| Single | One at 10 | 2 × 1,040 | 1,449 |
| Pair | One each at 10 and 3 together | 2 × 20 | 39 |

The [acquisition](acquire.py) runs both worker traversal orders. It checks the original histories and records the eight signed continuations after **every** new admission. The reader verifies each internal issue against its receipt, in directed order, checks each local balance and cyclic issue order, and compares the totals with an independent serial service. All eight words repeat in the second cycle on each copy. The older records grow throughout. It is the future response that recurs.

These are follow-up observations. We used the earlier books and the [door calculation](../phase_marks/DOORS.md#predicting-the-eight-answers-from-the-source-distribution) to select the preparations and predict the first-door words before native continuation. Selection, forecast and acquisition appear together in this publication. The phase averages, decoding lengths and dimension tests are retrospective. Neither priority nor repeated traversal supplies additional independent statistical trials.

## Fixed question, one evolving copy

Use the paid-door sums $(A,B)$ modulo $(1040,2)$ from [the earlier proof](../phase_marks/DOORS.md). The two preparations start at $(640,1)$ and $(350,0)$. These are also the only two starting reports across the 288 original settings. At clearance the eight last doors lead to collection, and the two sums identify the next doors uniquely among the 2,080 such vectors. One new grant at 10 translates the pair by $(483,1)$. Since 483 is coprime to 1,040, the orbit length is 1,040. The parity of $A+B$ is constant, opposite on the two starts. The two orbits therefore exhaust the possible reports.

An unknown starting report gives a cyclic shift of one of these two recorded words. The [reader](books.py) sorts every rotated word and compares neighbours. Words sharing a prefix occupy a contiguous interval in that order. The following worst cases are exact.

| What 10 reports each time | Longest ambiguous prefix | First sufficient length |
|---|---:|---:|
| First door, all three options | 241 | 242 |
| First to 23 | 241 | 242 |
| First to collector 42 | 242 | 243 |
| First to 3 | 274 | 275 |

For the first-to-23 bit, start after 314 commands on preparation 0 or 517 on preparation 1. The first 241 bits coincide and the next differs. The apparatus has to signal the local grant and wait for clearance. No other observer sends a report to the decoder. Each grant advances the system. A full 1,040 commands restore its door report. The earlier eight-question protocol can vary the sites and amounts to change the question.

Consequently a **single predictor** given one initial memory per possible starting report, identical future requests and no external information must have at least 2,080 classical states or quantum dimensions to answer those 242 questions with certainty. The entire binary word is one measurement with mutually exclusive outputs. Each correct input needs orthogonal support. The translation itself supplies a 2,080-state deterministic predictor, also implementable by a unitary permutation and a fixed projective readout on basis preparations. This is the memory of the stipulated predictor. It does not count dimensions of a physical horizon.

**Control.** Move 104 grants from 3 to 10, holding the earlier matched background fixed. This changes the code by $104(290,1)=(0,0)$ in the two groups. The [archived contrast](../phase_marks/DOORS.md#what-10-actually-records) and the code test therefore permit different earlier payment histories with identical future answers to every such grant question. Decoding the report does not reconstruct the earlier funding or weigh a source.

## A change of clock rate fails an exact comparison

On the single program let $b_j$ be the first-to-3 bit, with j taken cyclically. Define
$$
 H_k=\sum_{j=0}^{N-1} b_j b_{j+k},\qquad p=H_0/N,\qquad
 C_k=\frac{H_k/N-p^2}{p(1-p)},\quad N=1040.
$$
This is a uniform average over starting positions. We choose those weights explicitly.

| Starting command | $H_0$ | $H_1$ | Minimum over every cyclic lag |
|---|---:|---:|---:|
| 0 | 483 | 86 | 86 |
| 1 | 483 | 88 | 88 |

Suppose the two normalized lists through lag N came from one stationary correlation $C(t)=\int e^{-i\omega t}d\mu$ on grids of spacings $\Delta_0,\Delta_1>0$. Each list gives $C(N\Delta_i)=1$. Hence each phase is an Nth root of unity almost surely on both grids. There is nonzero frequency mass. Therefore $\Delta_0/\Delta_1=a/b$ for coprime positive integers a,b. Both records have least period N because a shift with correlation 1 leaves the word invariant and its weight 483 is coprime to N. The sampled phases on the common finer grid $\Delta_0/a=\Delta_1/b$ are Nth roots too by Bézout. Thus a and b must both be units modulo N. The two lag lists can only be permutations by multiplication by a unit. The minima differ. In fact no lag in the second list gives 86.

The door matters too. At the same admissions the first-to-23 lists of autocorrelations agree between preparations. So do the first-to-collector lists. On the issue count, marking only a first issue that pays 3, the two words are 483 copies of 100 and of 010. They have identical autocorrelations. The [repeat reader](repeat.py) checks all three comparisons.

The result requires exact equality, a common spectral law and a constant step in each book. It allows unrelated time origins. Separate preparations can give different correlations. Also, with nonzero tolerance and unbounded energies, one common thermal scalar model can approximate these finite grids arbitrarily well if the step ratio is irrational. For each pair of target phases use their product probability. Pick an arbitrarily large positive frequency approximating both phases by density of irrational rotations, with the first phase exact. Use one ground level and one excited level per pair. Assign each transition its product probability divided by one plus its Boltzmann ratio as upward mass, with the remaining mass on its reverse. The reverse mass tends to zero as the frequencies increase. This gives convergence at every lag on the two finite grids. No bound on the apparatus bandwidth is in the records.

## What changes on the observer's issue clock

On the pair program command 0 gives the first doors **20010220200200200202**, where 0 pays 23, 1 pays the collector and 2 pays 3. Only the fourth admission starts with a payment to the collector. The code advances by $(676,1)$, of order 20. On command 1 there are nine starts to the collector in the same number of admissions.

Keep command 0. On every **issue** at 10, mark 1 if this is the first issue after its local grant and it goes to the collector. Otherwise mark 0. This is a local question with one positive answer in 39 issues. Counting only the first issue after each grant gives one positive answer in 20 observations. The grant and issue comparisons are distinct. Counting all collector payments without the first-issue condition would give a trivial period three from the door rule.

## Sharp scalar comparisons

For either single-hit word of length $n=20$ or 39 the normalized correlation is 1 at lag zero and $-1/(n-1)$ at all other cyclic lags. Its matrix on n dates has rank $n-1$ and kills the constant vector. An unsymmetrized thermal fit of this scalar list has the following minimum dimensions.

| Clock | Infinite temperature, $\beta=0$ | Finite $0<\beta<\infty$ | Sharp binary question, same mean and correlations |
|---|---:|---:|---:|
| 20 commands | 6 | 7 | 20 |
| 39 local issues | 7 | 10 | 39 |

At positive inverse temperature the [positive-gap test](README.md#a-positive-frequency-test-on-arbitrary-dates) requires at least $n-1$ different upward gaps. It retains both scalar lower bounds through the errors specified there. In energy units $2\pi\hbar/(n\Delta)$, where $\Delta$ is the proposed time per sample, the following lists attain equality in dimension.

* For 20 take $0,1,2,9,19,34,45$.
* For 39 take $0,6,13,49,85,87,110,138,154,183$.

Their positive differences cover every nonzero residue. Select one upward transition per residue r with Boltzmann ratio $q_r$. Give it mass $(1-q_{n-r})/[(n-1)(1-q_rq_{n-r})]$ and its reverse $q_r$ times that mass, as in [the thermal construction](VISIBILITY.md#an-exact-sparse-construction). This assigns each nonzero residue weight $1/(n-1)$ and no weight to zero. The [certificate](sharp.py) checks both lists.

At zero inverse temperature either sign suffices. The centered sum over n sample dates has zero squared norm, so all active phases are nonidentity nth roots. Fourier inversion requires all nonzero residues. At 39 the 38 nonzero residues exclude six levels, and $0,1,2,4,13,18,33$ suffice. At 20 five levels would need all ten unordered pairs to realize ten circular distances, including five odd distances. All those levels must have integer differences in the stated units. A partition into x even and $5-x$ odd levels gives $x(5-x)$ odd distances, never five. Six levels $0,1,2,3,6,10$ suffice. Use equal mass per residue, splitting a self-opposite phase over the two signs.

For the 1,040-command records the [reader](books.py) divides each first-to-3 indicator polynomial by every nontrivial cyclotomic factor of $X^{1040}-1$. None divides either polynomial. All 1,039 nonconstant modes therefore have positive power. The positive-temperature scalar dimension is between **47 and 65**. For the upper bound use energies 0 through 31 and multiples of 32 from 32 to 1056. Each integer gap from 1 through 1,039 occurs. Replace $1/(n-1)$ in the preceding construction by the desired normalized Fourier power at r, which equals the power at $n-r$.

## Requiring a binary outcome

A scalar thermal fit may use arbitrary real outcome values of its Hermitian observable. Now require a projector P with the measured mean p, fitting the unsymmetrized correlations of the actual binary question. For a cyclic word with k hits in n samples, $p=k/n$. Centering gives
$$
 \operatorname{Tr}\rho\left(\sum_{j=0}^{n-1}(P(j\Delta)-pI)\right)^2=0 .
$$
The Gibbs preparation has full rank. The operator in parentheses vanishes. Taking its ordinary trace gives $\operatorname{rank}P=dp$. Thus the reduced denominator divides d. This requires dimensions 20 and 39 above and **1,040** for each first-to-3 word.

The 1,040 bound uses the admission number. The issue version of the first-to-3 question has reduced denominator three and needs exactly three levels by the same argument and construction. The [sequential test](REPEAT.md) treats the 20 and 39 comparisons with imperfect repeatability and a general yes effect.

All three bounds are attained. Use n equally spaced energy levels in the stated units, and let P project onto exactly the yes positions in the Fourier basis. Each step shifts the Fourier basis cyclically. The translated projectors commute at these dates. Every Fourier position has Gibbs probability $1/n$, so the same model reproduces the complete uniformly shifted binary record, including joint and sequential samples. No new input selects the phase.

These are conditional dimension tests of a common instrument with a specified clock. A cyclic average of classical recorded answers does not establish the imaginary part of an unsymmetrized laboratory correlation, thermal equilibrium, unitarity, or equal proper durations per grant or issue. The repair process uses supplied grants throughout. It establishes no self-starting oscillation.

Run `python3 -IBS books.py` and `python3 -IBS sharp.py` here. For native replay use `python3 -IB acquire.py` with the reference environment.
