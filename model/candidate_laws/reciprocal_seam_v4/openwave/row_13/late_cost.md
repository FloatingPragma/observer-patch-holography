# How long does the lower cost last?

**The two persistence readings stay fixed while the cumulative price advantage disappears.** Start column 6 of the [four-pass preparation C](filtered_split.md). Compare prices every twenty sweeps from release. The cumulative mean is below every tested independent division through sweep **1,220**. By **1,240** it exceeds the price of a feasible independent pair, and it remains above that reference at every checkpoint through **2,000**.

[Calculation](late_cost.py) · [Block readings](late_cost.json) · [Bounds](test_late_cost.py) · [Uninterrupted independent controls](continuous_split.md)

**[Does subtracting work change the crossover?](cycle_work.md)** The same two checkpoints bracket the reversal after subtracting or adding the net work on both guides.

## Read the actual visits on fresh copies

Keep the same twelve holders from 1557806156 to 1557806862, electric writes, zero exterior, parked faces and continuing records, including waits. This is a simulated follow-up on the path from release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [single-sweep control](../row_15/clock_alias.md#what-happens-to-the-price-later) motivated the choice of input and long exposure. The checkpoints are exploratory.

Each sweep uses four local counts. In each consecutive block of twenty sweeps choose the measurement sweep uniformly. For each of its four visits j use a separate copy. Use the [binary cost meter](protected_split.md#what-the-holders-compare), counting tests of other visits as misses. It reports the contribution at visit j divided by 32. All preceding visits evolve freely. Sum the four frequencies and multiply by 32 to get the block mean in radians per sweep. Averaging complete blocks gives the cumulative mean. Absolute error 10⁻⁶ per frequency including calibration and rounding costs at most .000128 on either mean, without assuming independent errors.

| End sweep | Elapsed local counts | Last twenty | From release |
|---:|---:|---:|---:|
| 20 | 80 | 2.67419 | 2.67419 |
| 620 | 2,480 | 3.49252 | 3.07628 |
| 1,000 | 4,000 | 3.99494 | 3.33606 |
| 1,200 | 4,800 | 4.22963 | 3.46568 |
| 1,220 | 4,880 | 4.25878 | 3.47868 |
| 1,240 | 4,960 | 4.28955 | 3.49176 |
| 2,000 | 8,000 | 5.32151 | 3.98917 |

## Which comparison changes first?

Keep a single dividing link disconnected throughout each [independent trial](continuous_split.md). Each fragment carries a neutral colour determinant and its assigned neutral stock. The independent mean exceeds 3.468 on every complete block of four sweeps. An explicit stationary pair costs less than 3.482 on every horizon.

* For the **last twenty** sweeps, all thirty blocks ending through sweep 600 fall below the lower bound. Each of the remaining seventy blocks exceeds the feasible pair.
* For the **cumulative** comparison, all sixty checkpoints through sweep 1,200 fall below 3.468. All checkpoints from 1,240 exceed 3.482.
* At **1,220** the cumulative result falls between those two bounds. For every division except 6 + 6 the four-sweep lower bound already exceeds 3.52. For 6 + 6 use 20 blocks of 61. On each half sum the 61 pulled-back visit prices, divide by 61 and subtract 1.74065 times the identity. The full Cholesky residual is below 10⁻⁸ in maximum absolute row sum. Allowing .0001 per half on the complete 61-sweep average, including propagation and this residual, gives a combined floor above 3.481. The measured mean plus its error is below 3.479.

The twenty-sweep spacing limits the reported crossover. The bounds apply to fixed independent divisions, including entangled initial inputs, with no reset between sweeps. The joined trials keep the bridge active throughout. There is no observation of a breakup at either crossing.

## A separate comparison at the last count

At count 8,000, compare the next sweep with a bypass at both calibrated phases. The plus rates are .981698430 and .374124118. On another copy the [two successive minus ports](double_port.md) give .000693620 per release. All three match their initial readings to the stored precision. Their invariance follows from the intact periodic motion. The nonzero remainder outside the two-determinant space therefore persists even while the cost rises.

This rules out using these visit means as an always lower binding price for the full C family. It leaves open other preparations and a conserved energy measured against an independently identified rest reference. Nothing here changes the law or converts observer counts to seconds.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.late_cost"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_late_cost" "$p.test_continuous_split"
~~~
