# Can three observers distinguish spatial dispersion on their own clocks?

After release, each of three separated observers sees the phase of a local disturbance reverse on successive clock receipts. Changing the two neighbours’ launch phases reverses the spatial pattern while the central observer keeps exactly the same rhythm. Both an independent oscillator at each site and one positive-speed massive wave equation reproduce **every one of the eight measured sign patterns** on the enrolled ticks. Their agreement tells us which clock and wavelength measurements OW-30 still needs. [Preparation fixed before running](PLAN.md) · [Native acquisition](acquire.py) · [Independent reader](read.py)

## 2a · Phase and a contact ruler

On the unrotated bounded Level 202 opening the readers, from left to right, are **65266, 65180 and 64128**. Their own clock payers are **65173, 65157 and 62721**. Four paid contacts connect the first two readers and four connect the next pair. Each contact operated in both directions. In a separate acquisition of the same runs, the other neighbours supplied their books too. The reader checks both sides of the clock and signal contacts, and compares each clock payer’s book with the blank through the last clock issue scored. [Original receipts](books.json.gz) · [Additional payer receipts](payers.json.gz) · [Contacts and positions](positions.py)

Use three disjoint copies of the [same seven-station orbit](../README.md) on one four-stripe opening. At each copy, pay two real jobs early to choose the first phase or the opposite phase. Then release every prepared change and allow ordinary repair to settle. The background traffic uses the work supplied to the opening. Each reader counts receipts from its own clock payer and records whether its companion also paid before the next issue closed that intake. On the blank, all three initially read 1. The uniform launch calibrates their relative signs by tick ordinal. The comparison assumes that correspondence only within the enrolled window. The number of contacts supplies a ruler in network links. A physical distance and synchronization between observers need their own evidence.

| Launch phases from left to right | First readings | Second readings | Third readings on bounded Level 202 |
| --- | --- | --- | --- |
| First, first, first | 000 | 111 | 000 |
| Opposite, first, opposite | 101 | 010 | 101 |
| Blank | 111 | 111 | 111 |

The other six three-source settings and the three single-source preparations also match their forecasts. Across 288 openings the readers recorded **864/864** enrolled bits on complete Level 5 and **1,296/1,296** on the bounded Level 202 patches. The totals include repeat mountings under three rotations, changes of intake priority and both service scans. Each Level 5 comparison enrolls two ticks, each Level 202 comparison three. Across all settings the correct initial runs ranged from 6 to 12 bits at Level 5 and 13 to 22 at Level 202. Three locally prepared disturbances give this comparison. The records establish where they can be read. Propagation of *one* common wave between the three readers is an additional hypothesis.

## 2b · Two readings that distinguish the sampled equations

Translate a zero bit to −1 and a one bit to +1. At the central reader call the resulting sign `f`. With the stated clock correspondence the uniform preparation has spatial second difference zero. At the same central phase the alternating preparation has spatial second difference −4f. Both have temporal second difference −4f in the three-tick Level 202 record.

Suppose one homogeneous update on those measured ticks and links satisfies

```text
f(next tick) − 2f + f(previous tick) = a [f(left) − 2f + f(right)] − b f.
```

The uniform reading forces b = 4. The alternating reading then forces a = 0. Any proposed positive a has a worst error of at least 2a in the two normalized equations even if b is refitted: the two predicted values differ by 4a and the two observed values agree. This tests this sampled update on the enrolled correspondence. It does not measure a continuum propagation speed.

A [direct work calibration](local_price/README.md) gives the same signed amplitudes from an independent purchase: for a measured price P in grants, f = 21 − 2P. Fifty-four purchases and fifty-four one-grant controls verify the gain on both bounded collars. Thus the sampled update with positive a also fails for this locally priced observable under the enrolled correspondence.

The initial timing instrument supplies a bit. Treating its two values as exact field amplitudes matters here. If it measures only the *sign* of a variable amplitude, even the same discrete equation admits positive spatial coupling. Take a = 1/1,024 and b = 4 − 5a. On an infinite line with period-four initial signs, set the second sample to the negative of the first. Exact rational updates preserve every predicted sign through tick 22 for all sixteen initial patterns. This is a comparison model for the single-release signs. It includes both the uniform pattern and a globally alternating pattern. Its amplitudes change between ticks.

**A positive-speed control.** Even if each tick lasted exactly T and each adjacent pair of readers were separated by the same distance d, a continuum massive wave can give the same data. In the equation ∂²f/∂t² = c² ∂²f/∂x² − μ²f, set μ = π/T and c² = 8d²/T². The following three standing waves satisfy this one equation.

| Spatial profile | Angular frequency | Relative values at −d, 0, d at time zero |
| --- | --- | --- |
| Constant | π/T | (1, 1, 1) |
| cos(πx/d) | 3π/T | (−1, 1, −1) |
| sin(√3πx/d) / sin(√3π) | 5π/T | (−1, 0, 1) |

Each time factor is a cosine. On ticks nT every mode has the same factor (−1)ⁿ. The three spatial columns are independent, so their amplitudes can realize **any** initial sign triple. The reader constructs the amplitudes exactly and checks all eight triples. This is an observational ambiguity even under the stronger clock and ruler assumptions. The speed and amplitudes of this control were chosen to exhibit the ambiguity. The [three purchased work distances](../work_ruler/README.md) form a strict triangle if their square roots are Euclidean distances. On each measured triangle there is a direction onto which the three sites project at equal intervals. Waves constant in the perpendicular direction therefore retain this sampling ambiguity on that ruler, even on the wider collar where the two side lengths differ.

A [second clock payer](../subclock/README.md) gives a mark between successive ticks; its fractional duration is open. A phase-aligned observation at T/4 at the central reader would distinguish the *two particular pure standing modes* used for the uniform and alternating examples. Their cosines are then +√½ and −√½. Distinguishing arbitrary mixtures additionally requires spatial or frequency resolution. A measurement of the physical dispersion relation must identify a single free mode over a measured separation, establish the clock intervals and compare with independently fixed rest energy and signal speed. [Local phase-sensitive work](../../orbit_work/README.md)

Run `python3 -IBS read.py` to reproduce the comparisons from the checked-in books. With the native simulator dependencies installed, `python3 -IB acquire.py` reacquires the twelve preparations at each of 24 mountings and compares both archives with the committed bytes.
