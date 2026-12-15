# How many settings reveal all fifteen six-holder changes?

**Four fixed settings suffice and three cannot work** if each holder reads one letter in either of two fixed mutually unbiased bases. Five settings simplify the calculation and reduce sensitivity to detector error.

[Six-holder source](six_way.md) · [Decoder](six_readings.py) · [Exact checks](test_six_readings.py)

## 2a · The records to compare

Use the [Level 4 guide](six_radii.md) 288–291–290–481–483–480 indexed 0–5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. At the matched preparation cut before A, stop a fresh copy for each trial. No visit intervenes. Each holder reads in the assigned red or blue basis, for example the ordinary three letters or their Fourier basis. Compare all six labels from the same trial, retaining every outcome. Take the test mean minus the reference mean separately at each setting.

The calibrated family has difference Σ tπ Xπ/729 with Xπ the product of 3 Swap−I on the three pairs of a perfect matching π. Use the source's budget Σ |tπ| ≤ 1/2048. The settings and preparation are supplied. These are exact predicted detector responses.

For matching π form the product Yπ of 3[same letter]−1 over its pairs. A factor of Xπ on two measured rays contributes three times their squared overlap minus one. An edge across bases thus erases its matching's entire contribution. For a six-letter word the probability change is exactly

    (1/729) Σ tπ Yπ(word),

summing only matchings whose edges stay within bases. The product means capture the entire change visible in the histogram because those same products span its possible changes.

## The better conditioned choice

For each j from 1 through 5 put 0 and j in blue and the other four in red. Only the three matchings containing 0j survive. Use the same trials for all three products. Write y for the three measured differences. The response matrix has diagonal 8 and off-diagonal 4, verified by summing over all 729 words. Hence

    tπ = (yπ − Σ y/4)/4.

These five groups cover every coefficient once.

## The minimum choice

Use blue pairs 01, 02 and 03 as above. Replace the last two settings with one all-red reading. Write y for its fifteen product differences. For each edge e compute

    Σ_{π containing e} tπ = Σ_{π containing e} yπ / 8 − Σπ yπ / 48.

Indeed the all-red response G is the Gram matrix of the fifteen products under uniform words. Its entries are 8 for identical matchings, 4 for a shared edge and 2 otherwise. For the indicator h of matchings containing e, Gh = 8·1 + 8h and G1 = 48·1. Of the six remaining matchings each uses 04 or 05. It also contains an edge a5 or a4 respectively with a in {1,2,3}. The other two coefficients contributing to that edge total are already known. Subtract them.

**Lower bound.** An all-red or all-blue histogram has the same rank-ten response. An odd split detects nothing. Each two–four split detects just three coefficients, whose sum is already in the all-red span. Thus three settings give rank at most 14 with a common-basis setting or at most 9 without one. The budget contains a neighbourhood of zero, so these rank losses allow genuine ambiguities. This counts distinct fixed basis assignments, allowing arbitrary processing of their full histograms.

**Control.** Sum the six matchings from 012 to 345 with permutation signs and scale by h = 1/12288. The first three settings, all red and blue pairs 01 and 02, have zero change on every word. The largest absolute product change for blue pair 03 is 4h. The first cancellation is a determinant of a rank-two letter table. The two splits each exclude all six matchings.

## Resolution and scope

| Settings | Largest coefficient error for product differences accurate to ε | Sum of squared word ranges, maximum R |
|---|---:|---:|
| Four | 19ε/16 | 387/16 |
| Five | 5ε/16 | 81/16 |

The error multipliers are the largest absolute row sums of the stated inverses. For sampling, apply each inverse row to the products **together** on each word in a setting. The checks enumerate the resulting ranges. With N independent trials per arm per setting, Hoeffding's bound and a union bound give probability at most 30 exp(−Nδ²/R) of any coefficient error exceeding δ. The bound allows the products from one word to be dependent.

The decoder takes one table of 729 word counts per arm, ordered by setting and then lexicographic letters. It estimates the specified fifteen changes. Extrapolation to arbitrary preparations, uncalibrated bases or a gravitational effect would need a separate comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_six_readings"
~~~
