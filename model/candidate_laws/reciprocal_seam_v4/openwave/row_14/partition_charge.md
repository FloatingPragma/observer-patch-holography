# Can another boundary select two sharp charges?

**No fixed nine among the ten works.** At every chosen count every preparation in the [four low lines](../row_13/steady_floor.md) gives both the neutral and positive answers. Even a reader receiving every terminal electric report has single-trial success below **.929** for any two equally likely preparations in those lines. The bound for a single fixed subset total is **.852**.

[Calculation](partition_charge.py) · [Bounds](partition_charge.json) · [Controls](test_partition_charge.py) · [Three signed groups on two lines](steady_charge.md)

Use the same simulated launches on ten occupied holders from 1557806147 to 1557806862 with zero exterior and retained electric writes. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the path and order. Count continuing local records including waits, four per sweep. At one agreed stop the holders report the differences of their two adjoining oriented cut fluxes. In thirds of e these give +1 for a colour, 0 for an upper and −3 for a lower. Every release counts, with no intermediate measurements.

## All subsets and all inputs

At each of the four offsets map the four line coefficients to the guide by V. Later whole sweeps only change these coefficients. In each of the 1,260 charge layouts x retain the five unresolved colour alternatives as rows of Vₓ. The effect Aₓ = Vₓ† Vₓ gives the probability on any input. Equivalently, observers can reconstruct all entries from frequencies on the four columns and the normalized sums of each pair with relative phase 1 or i, as in the [two-column comparison](../row_13/steady_pair.md#why-the-bounds-have-no-last-sweep). The calculation uses the simulated amplitudes directly.

* The smallest singular value of every Vₓ exceeds .000375 before allowances. Every electric layout therefore occurs with probability above 10⁻⁷ on **every** input. Even unambiguous identification with abstentions is impossible from the exact terminal charge record alone.
* Sum Aₓ for each possible total of a chosen subset. Complements negate that total, so 511 subsets suffice. For each nonempty proper subset, no single total has probability above .855. For each subset the sum over totals of the minimum eigenvalues exceeds .297 after allowances. This much probability is common to both distributions, so even optimal equal-prior classification succeeds with probability below .852.
* For a nine, zero total occurs with probability between .035 and .370. Total +e occurs with probability between .030 and .438. The excluded seat then has the upper or lower respectively. A colour there gives −e/3 on the nine.

## Even using the entire record

Let rₓ = tr(Aₓ)/4 and form the linear map on Hermitian inputs

    T(H)ₓ = tr[(Aₓ − rₓ I) H] / √rₓ.

For two density matrices the difference H has zero trace and Frobenius norm at most √2. Their total variation distance is half the sum of √rₓ |T(H)ₓ|. Since the rₓ sum to one this is at most ‖T‖/√2. The largest singular value of the flattened coefficient matrix is below 1.212. Equal-prior success is at most one half plus ‖T‖/√8. This covers any classical rule applied to one complete report, including choosing a boundary afterwards.

The [line calibration](../row_13/steady_floor.md#counting-the-lines-and-numerical-scope) gives column error below .000002 up to phase, hence under .000004 for all four together. Allow .00001 total norm error including propagation and numerical evaluation. This also bounds each singular-value displacement of Vₓ and the change of any event probability by pure-state trace distance, including the event chosen by an optimal reader. Allow this probability error for each of at most thirteen subset totals. The receipt reports computed quantities in billionths. The support statement is conditional on the calibrated motion, not a claim that a finite sample resolves every rare pattern.

**Controls.** At release ask only whether 1557806862 holds a colour. Use the orthogonal extreme eigenvectors of this compressed question as two equally likely inputs. The one-bit success exceeds .638. On sharp controls outside the four-line space put the upper or lower at that seat and read the first nine. Their totals distinguish the two with certainty. Ensemble inference, coherent tests and joint charge and exchange readings remain separate possibilities. The result excludes assignment of an exact species by these terminal charges on this guide.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.partition_charge"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_partition_charge"
~~~
