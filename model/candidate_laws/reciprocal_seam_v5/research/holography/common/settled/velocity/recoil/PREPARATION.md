# Getting a moving negative mark from zero initial fields

**A preparation that succeeds about once in eight attempts.**
Start with a vacancy and a double on a spare contact. A strict
repair supplies a negative single. Two measured transfers along
the line give the electric readings for free propagation. The
subsequent positions and beat agree with the experiment that
supplies those fields directly. This is a controlled preparation
on replicas of the [two registered openings](PLAN.md).

[One-pass calculation](source.py) · [One-pass readings](source.json) · [Two transfers](transfer.py) · [Complete attempts](transfer.json) · [Independent checks](test_source.py)

## What is actually in the Level 202 records?

Use [World fork 204](../../returns/README.md), job
`20261216-v5-r13952-02`, seed 2026120202, shot 0. Check
the [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json)
with SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [111-home extract](../../returns/sites.json) has SHA-256
`1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`.
Both endpoints agree on rank and opposite signed fields for
137 internal enrolled contacts. Absolute readings 0, 1, 3 and
4 occur on 100, 14, 8 and 15 contacts. In order from
1600534558 to 1600534774 the line records nine zero fields then
two +4s. The final loads are 1,0,1,1,1,0,0,0,1,1,1,2.
The final double alone prevents releasing that whole word as
a line of singles and vacancies.

**Why one pass misses the equal-price setting.** On an edge
offered once from zero the electric reading is a difference of
charges in {−3,0,1}. Its absolute value cannot be two. The
[alphabet check](test_source.py) also enumerates every local
outcome. With only 5 and the positive triplet present, subsequent
exchanges change each field by multiples of four. They preserve
the exclusion. A vacancy in the preparation stage permits a
unit crossing and removes that obstruction.

## What one primary pass can do

On the isolated lines of the [plan](PLAN.md) start a strict pair
at the first home and its earliest available spare. Keep the
orientation giving the negative at the first home. Along the
remaining line a double can exchange with a positive single to
its left. Each such crossing leaves −4. A later exchange with
a spare positive discharges a double. Keep the ordinary contact
order. First select the prescribed incoming stocks and path,
then ask for the signed field and both loads after each contact
on sharp copies. Sum over the private bit. These extra questions
are part of the apparatus. A failed trial stops at its first
miss. Each listed fair question halves the retained weight,
so failure at the j-th fair question has weight 2⁻ʲ.

**Choosing the path.** For a released negative among positives
the difference of squared fields per crossed edge is +16 at
zero and −16 at −4. Keep edge zero clear for the source.
In units of 16 track the running sum of these changes and
whether the previous edge carries a double to the left. A
double entering site j from the right can continue left if
that outgoing contact serves later. Otherwise it needs a later
spare there. If both moves occur in the opposite order, start
with a double at j and discharge the incoming one. Those cases
are sufficient within the specified routing family. For each
cap on the absolute sum keep the least sum of squares at each
pair of running sum and previous choice, then the fewest
discharges, then the lexicographically first path. The next
choices depend only on this pair and the fixed contacts. The
first feasible caps are 2 and 3. Exhaustion independently checks
the twelve-home choice. No assertion of optimal transport
follows from minimizing these electric costs.

| Line and direction | Fair questions | Mean from changed fields | Without double crossings |
|---|---:|---:|---:|
| Level 202 from 1600534558, service 5 | 8 | 2.7752 | 0.8367 |
| Level 4 from 3584, service 43 | 90 | 3.7076 | 2.0952 |

On each admitted preparation the mean is the sum of rates of
changed links. A fresh terminal negative charge panel checks
the same mean. The field estimates have error below 0.0002.
Hoeffding on the sum of independent contact frequencies gives
4√(95/N) plus 95 times 10⁻¹⁰ for rounding over at most 95
contacts, for N = 2³⁶ conditional questions per link.
The 90-decision result is a calculation conditional on an
exceptional branch. The grouped draws start after selection.

## Two transfers change the cost

Reverse the short line and keep the long line in its original
direction. Retain all its contacts plus the five leaves or
additional homes in the following table. The receipts give
the orders including the initial offers. Add 1600534000 to
the Level 202 addresses.

| Opening | Launch | Extra positive | Strict pair, vacancy then double | Two empty outlets |
|---|---:|---:|---:|---:|
| Level 202 | 774 | 775 | 773, 762 | 546, 553 |
| Level 4 | 3584 | 2560 | 3328, 3331 | 768, 0 |

All line homes start with label 1. All retained links start
at zero. Hold the exterior. Run one primary offer per retained
edge. The strict comparison comes before the contact joining
the pair to the apparatus. Keep the signed −3 reading and both
single loads. This selects 5 at the first spare of the pair and
4 at the second. Both outlets must remain empty. All three
decisions are fair, giving primary acceptance 1/8. All other
retained primary contacts see equal loads.

Drain the last home into the first outlet. Move that vacancy
to the launch by transferring one positive to the right on
each successive edge, starting at the far end. Fill from the
extra positive. Repeat with the second outlet. Now fill from
the strict source, via the emptied extra home on the short
line. Each transfer uses two uninterrupted visits then the
destination's sharp load test. For a transfer on a link from
E to E′ the independent two-place formula is

    d = (E′²−E²)/216,   w = √((π/4)²+d²),
    P(transfer) = [(π/4) sin(2w)/w]².

All other fields have equal prices on the two alternatives.
The [Collider](line.mjs) instead composes both actual visits,
adds the two histories and asks the destination. After each
successful passage every line link has lost one unit. The
success record fixes the fields. The final mark is alone
among positive singles with outward fields −2. Freeze the
spares, retain the line priorities and start the two clocks.

| Opening | Fraction prepared | Final mean in contacts | Slow phase interval per service |
|---|---:|---:|---:|
| Level 202 from 1600534774 | 0.124121 | 4.6528 | [0.06677, 0.06730] |
| Level 4 from 3584 | 0.120588 | 42.6986 | [0.00067, 0.00148] |

Each setting uses 2⁴⁰ attempts in grouped draws. Every preparation
failure stage and every final location has a separate bin.
Compare the acceptance to the product of the measured-contact
probabilities within 4/√N plus 10⁻¹⁰. Given A successes use
4/√A plus 10⁻⁹ per position, including rounding of cumulative
bins before differencing. All terminal tables at the specified
services and all eight delayed tables agree with the direct
preparation within the combined allowances. The [frequency
reader](READERS.md) carries this larger error into the last
column. The final means use the individual positions in each
multinomial. Hoeffding on the range 0 to n−1 gives errors below
0.00013 and 0.0011 respectively. Across both preparation
experiments fewer than 100,000 marginal and mean comparisons
give a joint exception below 200,000 exp(−32) under the grouped
sampling law.

The procedure supplies sharp inputs, selected contacts, the
extra visits and the acceptance questions. The measured
preparation cost precedes the free interval. Neither the
apparatus nor its placement rates establish a spontaneous
population of these marks in the archive.
