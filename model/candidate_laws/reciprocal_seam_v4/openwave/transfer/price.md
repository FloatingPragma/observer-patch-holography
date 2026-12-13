# Can one local price follow the charges onto a longer guide?

**Adding one enrolled holder changes the answer.** On the four-holder guide a conserved mean can be read with triples. On its five-holder extension any conserved mean distinguishing two sharp placements must couple alternatives that change both endpoints together. Even allowing a separate calibration for the longer guide, a sum over shorter contiguous intervals cannot do this.

There is a quantitative prediction. Compare lowers at **24 and 2** with lowers at **24 and 21**. If the absolute difference in a conserved mean is Δ > 0, one of the phase comparisons below must separate two preparations by **more than .189 Δ**. This holds at both tested field settings.

[Detector](price.py) · [Probabilities](price.json) · [Independent interval certificate](price_test.py) · [Earlier four-holder calibration](../calibration/LOCALITY.md) · [Neutral proof](../calibration/INVARIANT.md)

## One more contact, same charges

Use the registered Level 1 path **27–24–2–5–21**, with priorities 12, 23, 10, 11. Start with identical colours at 27, 5 and 21 and lowers at 24 and 2. The left-to-right readings in thirds are (1,−2,−5,−3). Hold colours at 7, 23 and 20, with readings −1 on 5→7, −2 on 21→23 and −1 on 23→20. Other exterior links read zero. Parking 27 leaves the [original experiment](../calibration/locality.json). Releasing 27 adds its existing contact. Each participant counts continuing records from release, including waits. Count one visits 2–5 and, when enrolled, 27–24. Count two visits 5–21 and 24–2. Repeat without intermediate readout.

At setting one add one unit of circulation on 5→21→23→20→6→7→5 before release. All six links are enrolled. The only changed internal reading is on 5→21. The source charges are unchanged and the exterior is held fixed within each trial. No face evolves. The replay checks the charge balance of every alternative. For the neutral control replace the two lowers by uppers and all colours by vacancies. Start at zero field with or without the same circulation.

## What the detectors show

On four holders reuse the deposited matrix at both settings. On five use the [neutral sign sum](../calibration/INVARIANT.md#why-both-ends-matter) at all settings. Keep exactly its weights on the alternative pairs, with the full electric writes for each charged exchange. No matrix is fitted to a changed sweep.

On separate copies read each placement probability pᵢ and the two odd probabilities |vᵢ − z vⱼ|²/2 for z = 1,i on every weighted pair. Subtract the first odd probability from (pᵢ+pⱼ)/2 for the real part of vᵢ* vⱼ. Subtract the half sum from the second probability for the imaginary part. Use the diagonal weights on the pᵢ and add 2 Re(Qᵢⱼ vᵢ* vⱼ) per pair. The detector supplies the phase and coherent exchange comparisons with their electric records. These are calculated probabilities on the deposited wiring.

| Detector and preparation | At release | One sweep | Two sweeps |
|---|---:|---:|---:|
| Four, original | 3.026887 | 3.026887 | 3.026887 |
| Four, added circulation | 3.026887 | 2.991196 | 2.855600 |
| Five, charged | 4 | 4.182760 | 4.178026 |
| Five, neutral, either setting | 4 | 4 | 4 |

If every probability has absolute error at most ε, the mean error is at most ε times the sum of the absolute diagonal weights plus 4ε times the sum of the absolute real and imaginary off-diagonal parts above the diagonal. These factors are below 85 and at most 163 respectively. At ε = .0001 the one-sweep changes are resolvable with exact settings. On the neutral sector the electric phase is common to every placement, so the neutral proof carries through exactly.

## Why the fifth holder matters

Let U denote one complete sweep and Q a single Hermitian reading at each sweep boundary. Demand conservation on every preparation of this two-lower sector. Equivalently U†QU = Q. A sum of operators each acting on a proper contiguous interval has zero entries between any two words that change **both** endpoints. This necessary condition allows arbitrary diagonal costs, arbitrary dependence on the fixed fields and any corrections confined to four consecutive holders.

Index the lower positions from left to right starting at zero. Order the ten words by

    01  02  03  04  12  13  14  23  24  34.

Using zero-based row and column indices in that list take the nine entries

    (3,4) (6,2) (8,1) (0,8) (9,1) (1,8) (3,5) (4,3) (0,6).

Both endpoints change in each. Let M consist of these entries in the columns U, U², …, U⁹. The [interval check](price_test.py) gives the following enclosures for one million times det M.

| Circulation | Real part | Imaginary part |
|---|---:|---:|
| 0 | (−3.20871, −3.20870) | (−2.90309, −2.90308) |
| 1 | (2.26836, 2.26837) | (−3.71289, −3.71288) |

Because the identity vanishes on those entries, nonsingularity proves I,U,…,U⁹ linearly independent. A unitary on ten alternatives must then have ten distinct eigenvalues. Every commuting matrix is diagonal in this eigenbasis and interpolates as a polynomial of degree at most nine in U. Restrict that polynomial to the nine entries. If all vanish, M forces every nonconstant coefficient to vanish. This proves the stated obstruction.

**The phase test.** Let d be the row of differences between diagonal entries 4 and 6 of the same nine powers. Solve Mᵀy = dᵀ. The sum of |yⱼ| is below 5.94567 and 7.46299 at settings zero and one. By interpolation the difference between the two sharp Q readings equals the sum of yⱼ times the selected entries of Q. At least one entry has magnitude at least Δ/7.46299. Prepare equal superpositions of that pair including the associated links, with relative phases ±1 or ±i. The two opposite-sign mean differences have magnitudes twice the absolute real and imaginary parts of the entry. One is at least √2 times its magnitude. Testing all nine pairs covers the unknown choice. This requires supplied coherent preparations and a detector for the proposed price.

## How far can the four-holder calibration transfer?

Even on **24–2–5–21**, require only that the complex coefficient comparing lower positions 01 and 12 stays the same upon adding the circulation. These alternatives exchange 24 and 5. The two internal links of 24–2–5 agree across settings for each alternative. The readings from 5 to the outside of that triple change. A detector using those boundary readings could adjust this coefficient.

Allow all other entries to change independently, subject only to conservation and the absence of simultaneous endpoint changes in each setting. In order 01,02,03,12,13,23 form five columns per setting from the first five powers of its sweep. Take four rows (2,3), (4,1), (1,5), (0,5) separately on each setting, zero-padding the other block. Append the setting-zero rows minus the setting-one rows for (0,3) and (3,0) across the two blocks. These last two equations express equality of the coefficient and its conjugate.

One million times the real part of this ten-by-ten determinant lies between −5.15599 and −5.15598. Each block therefore has independent powers modulo the identity. Applying the previous interpolation argument in each block leaves only a constant in each setting. The four-holder exception requires a change in interference coefficients when moving between these settings.

## Certificate and limits

The check independently reconstructs each link value. For five holders start with (1,2,3,5), for four with (2,3,5), add the circulation to the last entry and subtract four times the number of lowers to the left of each cut. For active unequal labels apply the [two-alternative rotation](../../SPEC.md#the-local-comparison) with g = π/4 and half electric difference d. Its frequency is √(g²+d²). Keep the mean phase and pay the electric square on every idle or equal-label contact. The active pairs are disjoint. Interval matrix products and elimination at 40 decimal digits check the bounds, including exclusion of zero from every pivot. Floating point values select rows and pivot order only.

The exclusion concerns linear mean readings conserved for all preparations at the stated sweep boundary. It leaves open collective measurements, approximate conservation, other sectors and independent clock or work comparisons. It assigns no binding or rest energy to the [three groups](../row_13/README.md) or [isolated nines](../row_15/README.md).

Level 1 release `20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. From the research repository omit `--mounted` to check the deposited archive alone.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.transfer.price --mounted
    .venv/bin/python -B -m pytest -p no:cacheprovider -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/transfer/price_test.py
