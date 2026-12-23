# Can receivers measure the gap without the source's record?

[Hinge Pairs](README.md) · [Plan](REMOTE_PLAN.md) · [Preparation](remote.py) · [Reader](rings.py) · [Tests](test_remote.py) · [Constraint on a common speed](SPEED.md)

**Yes, on these prepared releases.** Remove every report received within two contacts of the source and of its matched reference. Six pairs of stations four contacts out, and another six pairs eight contacts out, independently recover a nonzero frequency threshold. They predict the relative signal twelve contacts out and a frequency read on a third disk. The signal spreads. No identification of a moving particle, proper time or physical mass follows. The final law remains open.

## 2a · What the receivers get

Use the [clock preparation](CLOCK.md) on a complete Level 5 sphere. The first three disks have centres 832, 1856 and 2880. The other three have centres 3840, 8000 and 10048. Rotate the charts as [planned](REMOTE_PLAN.md), so the incident tree side has colour 2. In each group negate the three signs incident on one centre in the opening. The second region supplies a comparison in the same release. The changed signs preserve all corner votes, so the tree repairs the same sides. On the regular disks the contacts, counts and signs then match except at the switch. Aligning the sign at that centre negates its launch. The difference of the two regions in this frame starts on one home alone.

At each station use only its external inputs and the replies received by its neighbours. Find the integer gain from a difference of inputs at the same corner and the corresponding difference of aligned replies. **The first implementation stopped on equal inputs at a station.** Use the first three groups of inputs and their replies for calibration. The third group uses replies at arrival 4. The first nonzero difference of recovered means at four contacts needs a return at 5. This change uses no signal ratio. The reversed release and blank were first run with this correction.

At each even arrival from 4 through 14 recover the three means from the [external comparisons](../hinge_corners/read.py). Put the corners in chart order. Compare corresponding stations in the two regions. The sum and the vector of differences from the mean give two separate channels. Each ring uses the six directions $(1,0),(0,1),(-1,1)$ and their negatives, in doubled coordinates. Each direction uses one pair of stations and their immediate neighbours. Their addresses are in the receipts in this order, grouped by radius. The tests check their disjointness. The largest required radius is $13+15=28$, within the prepared radius of 30.

For each channel divide the signal by its first nonzero value and remove the gain since that reading. For a vector, require every component to give the same multiplier, including a zero where the initial component vanishes. Unknown constant signs, frame permutations common to the comparison and amplitude scales do not affect the ratio. This uses exact words and matched preparations. A matched reference, spatial directions, contact map and grouping by local arrival are supplied.

## 2b · From three readings at a station to two frequencies

On a regular patch, carry the [corner labels](../hinge_corners/FREQUENCY.md#one-spatial-operation-and-two-frequency-tests) into one frame. In either channel let $B=3I-H$, with $H$ the [two-contact comparison](BALANCE.md). On the doubled chart, after the alternating sign, $B^2=6I-T$ where $T$ adds the six neighbours. Each application of $B$ changes coordinate parity and $B^2$ preserves it. Only even powers contribute between the origin and a station on this chart.

For $n$ pairs of arrivals the [uniform recurrence](README.md#2a--what-the-two-comparisons-measure) gives the Chebyshev polynomial $T_n(aI+bB)$ of the first kind acting on the impulse. Indeed the first step is $aI+bB$ and the later steps follow the polynomial recursion. The sum has $a=1-6/d^2$, the differences have $a=1-12/d^2$, and both have $b=2/d^2$ for input count $d$. **The estimator receives none of these numbers.** It tests this polynomial family with $a$ and $b^2$ free on each channel. Only the unordered branches are identifiable, so take $b>0$.

For a station at doubled axial displacement $r$, the first response occurs at $n=2r$. Write $p$ and $q$ for the next two readings relative to that first response. Expansion gives

| Contacts | First coefficient before station scale | $p$ | $q$ |
|---|---:|---:|---:|
| 4 | $-2b^2$ | $6a$ | $24a^2-4+40b^2$ |
| 8 | $8b^4$ | $10a$ | $60a^2-6+48b^2$ |
| 12 | $-32b^6$ | $14a$ | withheld beyond the run |

For example, the entries of $(6I-T)^k$ for $k=1,2,3$ at the second station are $0,1,12$. There is one straight walk of length two and six walks of length three. At the first station the first two entries are $-1,-10$. These counts give the inversions in the table. The forward calculation uses the polynomial recursion and counts walks directly.

At four contacts fit cuts 2, 3 and 4. Predict 5 through 7. Start over at eight contacts with cuts 4, 5 and 6. Predict 7. At twelve contacts use only the first value for normalization and predict the next. The six directions give 30 held ratios per active channel. No fitted value is taken from a later ratio. Each group uses a separate third home to measure two clock cosines from its first ten even sums and predict its next five sums. This uses the [local clock reader](CLOCK.md), with no station record.

## Results

At the same chart setting the lower spatial branch has zero response and cosine $a+3b$. Its companion has response six and cosine $a-3b$. The first of the difference cosines agrees with the slower clock oscillation. The second of the sum cosines agrees with the faster one.

| Run | Switch, reference, clock on the loaded group | Sum cosines | Difference cosines | Clock cosines |
|---|---|---|---|---|
| [14130257](remote_14130257.json) | 832, 1856, 2880 | $1,37/49$ | $43/49,31/49$ | $43/49,37/49$ |
| [14130258](remote_14130258.json) | 8000, 3840, 10048 | $1,37/49$ | $43/49,31/49$ | $43/49,37/49$ |
| [Hinge Corners 14130257](../hinge_corners/remote_14130257.json) | 832, 1856, 2880 | $1,13/25$ | $19/25,7/25$ | $19/25,13/25$ |

All 180 held ratios on the two Hinge Pairs releases and 90 on the control agree. In the unloaded group the sum gives $1,13/25$ and there is no difference signal. On the [blank](remote_14130259.json) both pulse channels vanish in both groups while both clocks continue. These are exact checks of repeated interiors with changed exteriors. They have no sampling interpretation.

At four contacts the first relative reading in the loaded difference signal is $222/49$ against $258/49$ in the sum. A local oscillator plus a scaled copy of just the sum outside the source fails. A different dispersive surface receiver can still imitate these finite observations. A packet carrying a range of frequencies can spread while the exact threshold mode remains stationary. The [common speed test](SPEED.md) gives another way to distinguish interpretations.

## 1 · What error correction protects

Each of the first twelve station pairs determines $(a,b)$ from its own two ratios. For two distinct parameter pairs **every one** of those twelve reports must differ. All eighteen determine $a$. A strict majority of the decoded reports therefore corrects five arbitrary substitutions for the pair, or eight for $a$ alone. The [tests](test_remote.py) replace five or eight decoded reports by the measured sum reports and recover the original difference parameters to the respective extent. They also check that the [repetition decoder](rings.py) refuses ties. We still require unanimous agreement on the undamaged receipts. This guarantee concerns reports after decoding. It does not repair shared errors of preparation, missing deliveries in the running law or a wrong spatial convention.

This is classical protection of an observable. Consider the proposed quantum encoding that writes two distinguishable parameter values into orthogonal records at every station. Tracing out even one such station kills the off-diagonal operator between the two encoded alternatives since the erased records are orthogonal. Their equal superpositions with opposite relative signs then give identical remaining data. No recovery on those data can restore both. This is the erasure issue in [Knill and Laflamme's quantum error correction criterion](https://arxiv.org/abs/quant-ph/9604034). A protected coherent degree of freedom would need an erased station whose records reveal no such distinction. No quantum update was used in the pulse experiment.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge_pairs.remote 14130257
python -B -m model.candidate_laws.hinge_pairs.remote 14130258
python -B -m model.candidate_laws.hinge_pairs.remote 14130259
python -B -m model.candidate_laws.hinge_pairs.remote 14130257 --control
python -B -m pytest -q model/candidate_laws/hinge_pairs/test_remote.py
~~~

Each receipt includes the pilot and full thirty-delivery SHA-256 under the [same independent replay checks](README.md#replay).
