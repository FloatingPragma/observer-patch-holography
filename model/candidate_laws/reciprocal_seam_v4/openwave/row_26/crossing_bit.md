# A two-holder reading of conserved exchange

**Either crossing can report the same conserved increment.** In this sector a
single yes/no detector contains all the information available to a single
crossing measurement whose outcome probabilities depend only on the
increment. Keeping extra labels can reverse the sign of an entropy comparison.

[Calculation](crossing_bit.py) · [Trial counts](crossing_bit.json) ·
[Independent reductions](test_crossing_bit.py) · [Scalar proof](OffsetBalls.lean) ·
[Conservation and action](../row_23/neutral_balance.md) · [Regional check](offset_balls.md)

## 2a · What the two observers do

Use the [six named holders](../row_23/neutral_balance.md) of entry 1235 in
order, Level 202 r13952, `20261203-electric-seams-v1`, seed 2026120202,
manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
On separate copies holders 2 and 3 or holders 4 and 5 compare the two
letters at their crossing. Resolve 00, 44, symmetric unequal and odd
exchange. Start just before the B contacts and use either that appointment
or the next one, after B and before A. Each continuing record counts,
including waits. End the trial on reading. The analyser and prepared copies
are supplied. These are simulated follow-ups.

Use the uniform twenty-word reference and admit **all** changes stationary
over BA (B first) that preserve the joint exterior on 1,2,5,6 at both
appointments. Write c for change of odd rate on 34 and b for either
crossing. The [exact matrix calculation](crossing_bit.py) checks the whole
four-dimensional difference space. On either crossing the four probabilities
change by

    (c−b, c−b, b−2c, b).

Both off-diagonal readings within the unequal sector vanish. The fixed total
of three uppers forbids the other coherences in this marginal. Every one-site
reading is unchanged. Two holders are minimal for a terminal local
measurement on one copy. Earlier interventions and later histories pose
different questions. See the [single-holder history](local_price.md).

Record yes on odd, on one sixth of equal outcomes chosen independently, and
never on symmetric unequal. Alternatively average the bounded scores
(1/6,1/6,0,1) for the rate. Only the randomized experiment defines the
binary entropy used here. With Q the [conserved ordered sum](../row_23/neutral_balance.md),

    p = 11/30 + (c+2b)/3,       ΔQ = 6 Δp,
    Δ mean active exchange price = π ΔQ/8 = 3π Δp/4 rad per local count.

Here c,b in the first line are relative to the reference. Use high minus
low throughout for contrasts. The input and wall conditions matter for the
price identity. For arbitrary moving inputs the end correction survives.

### Why this bit suffices

For any one outcome of any fixed crossing detector let its diagonal responses
in that basis be a,d,v,u. If only the conserved increment matters, changes
along (c,b) = (−2,1) times any small real number must cancel. Thus
u + 5v = 3(a+d). Both directions are accessible near the reference.
Substitution gives **v(1−p)+up** for the outcome probability
([Lean](OffsetBalls.lean), `one_bit`). The u's and v's each sum to one.
Sampling the outcome from those two distributions after reading the bit
therefore simulates every such detector on this family. This does not cover
an estimator that uses additional information about c and b separately.

On the bare 0,4 pair without an auxiliary system, a sharp projector
preserving local upper count has a+d equal to 0, 1 or 2,
and v+u equal to 0, 1 or 2. With the cancellation condition and rates in
[0,1] these imply u=v. Thus a nonconstant single energy-only outcome
requires a more general detector, such as the supplied thinning.

### Counts and controls

The [input file](offset_inputs.json) gives rational directions F, W and Z in
lexicographic order of occupied triples, real block then imaginary block.
Use the uniform reference plus or minus the direction divided by 4096.
R = W−F isolates the crossings. F and R each give π/8192 rad per count.
W = F+R and Z = F+(64/21)R check the [two original contrasts](entropy_chords.md).
Their linear dependence limits that check. Add a unit Hilbert–Schmidt
direction N from the matched kernel with c=b=0. Test N, W+N and Z+N too.
This choice need not coincide with a null direction used in another study.

All 28 comparisons (seven pairs of inputs, two appointments and two
crossings) agree with the conserved prediction. The largest absolute
probability error of the proposed bit is 0.00000774 rounded up. With 2³⁵ simulated copies per
panel the simultaneous 99% Hoeffding allowance for each high-minus-low
reading is 0.00002415 rounded up, including both scores on the same counts.
Counting half the equal events instead reads c. It misses the positive R
increment where the new bit changes by 1/6144. The trial counts use
aggregate sampling. The error budget excludes apparatus drift.

## 2b · Which entropy would source area?

For one fixed reference, use ΔK = change of expected negative log reference
probability. This is also the first-order entropy change there. For F and R
the bit gives the same **+0.000088956 nats** to the shown precision. For
the three-outcome reading merging 00 and 44 the change is
2(b−c) ln(4/3). Resolving all four gives 2(c−b) ln(3/2). The latter two
have opposite signs whenever c differs from b. Both retain enough information
to calculate the conserved increment.

Thus two observers can agree on this source increment while the register
for a fixed-volume entropy argument remains a physical hypothesis. A proof
must identify the relevant observable algebra and the same reconstructed
area, including any apparatus contribution. No proper-time scale, mass in
physical units or coupling to curvature follows from this bit alone.
