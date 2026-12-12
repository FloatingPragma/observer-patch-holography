# Could keeping the electric links fill the missing information?

**One terminal comparison is too small even with ideal access to the returned quantum systems.** Give one receiver the two returning stocks per successful appointment, their references, every operated electric link, both exact clock counts and a separately writable bit for each strict birth. At 99% recovery per message the full Level 202 upper bound is **0.406524 nats per owner** on the independent branch. The proposed horizon capacity is **0.40774206035**. That branch includes the conditional product preparation described below. This comparison does not measure a horizon.

[Design](DESIGN.md) · [Finite derivation and all assumptions](PROOF.md) · [Native comparisons](readings.json) · [Bounds](ceilings.json) · [Decoding lemma in Lean](Return.lean) · [Public capacity theorem](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex#L99-L127)

## What is gained by keeping the links?

At the end of the [registered comparison](../../../coupled/ELECTRIC_READERS.md) the matter pointers sum over the unmeasured electric returns. Observers could ask what even an ideal laboratory would learn if it kept **everything returned in both arms**. In this calculation it can wait for the clock reports and perform any single joint measurement on the returns. The source still chooses one of the 157 registered commands per grant, on the same frozen routes. There are no extra repetitions, separate circuits, hidden command transcripts or measurements mid-flight. The arms are fresh copies at fixed command. The primary sign is granted separately, with no intervening sign measurement on the coherent pair.

On the complete Level 4 preparation, hold all other grants fixed. Give an agreed reader every output of the named grants. These examples were chosen after looking at the commands. The orders in each pair have equal tick counts. The held reader using blade 22 or the formed reader using the X axis at the active end has a fair outcome for both choices. With the same hands and these classical readings alone, the best worst-case binary success is 50%. The [joint calculation](measure.py) gives the following probabilities.

| Source and receiver pairs | Commands | Success with first pair | With all named pairs |
| --- | --- | ---: | ---: |
| Held stock at 5→7, 14→15, 23→20, 34→35 | 25 or 49 | 88.7584% | 99.3616% |
| Birth and return on the same seam at 100→103, 166→167 | 32 or 149 | 95.8653% | 99.3676% |
| Different seams at 17→19, 122→123 | 32 or 149 | 95.8653% | 99.3676% |

The reader diagonalizes the difference of the two pure output projections on their two-dimensional span. If their squared overlap is z the two correct probabilities are both (1+√(1−z))/2. The calculation checks both separately. With three held pairs the result is 98.3845%, below the target. This is an ideal coherent receiver on actual booked routes, not a claim that the released detector already made this measurement or that only the links account for the gain.

No two trials of equal count at a single grant have orthogonal returns. Their squared overlaps exceed .38999 for held and .14999 for formed stocks. [Integer checks](measure.py) cover the rounded coordinate vectors with lower bounds .39 and .15. The norm error per vector is below 1.4 × 10⁻⁷, which costs less than 10⁻⁵ on a squared overlap. Products of any finite number stay positive. Thus at zero error, even keeping the links and exact counts, the largest alphabet on the **granted** channel has exactly 2^k × 4^g messages for k primary bits and g grants. One word per count class achieves this. This zero-error argument alone says little at 99% reliability.

## How the full bound works

Each arm is a unitary applied to half an entangled pair. The untouched reference remembers the input basis and the return remembers the output. Electric labels are determined by that pair. Keeping them restores the joint comparisons lost on tracing them out, but adds no independent command. Even with the signs and exact counts, the 157 commands per grant have substantial overlap. A finite calculation assigns prices to measurement coordinates so that **every** trial has low mean price. A weighted Cauchy inequality converts these prices into a bound on every possible collective decoder. The likelihood tail is charged only once for the entire message. The [proof](PROOF.md) gives the price witness, integer error checks and the concentration argument.

| Assumptions for the same two returns | Four clock outcomes | Exact exposure counts |
| --- | ---: | ---: |
| Reporters on radius 7,904, charging even the halo births | .325435 | .399436 |
| Fresh loads with independent nominations fixed in advance | .362619 | .452360 |
| Fresh loads, independent offers and uniform priority order within each family | .328237 | .406524 |

All are **ceilings** on log messages per reporting owner, rounded upwards. The middle right entry is inconclusive. The last row uses how the appointments compete. A held stock cannot visit a receiver already protecting a different pair. For a formed charge only the lower-address end can ask. A local count of possible winners with these two restrictions gives a bound on the whole sphere without extending a measured fraction from the slice. The last two rows hold except on a set of probability below exp(−400) over their independent preparations. Up to 91,149,111 predetermined home loads may be fixed. No such probability is assigned to the archive's deterministic seed.

The radius-7,904 report uses 93,721,681 reporting owners, 16,915,901 grants and all 4,107,926 strict births including the halo. It is a bound for those reports alone. The complete releases check the gate rule at Levels 1 to 4. [Calibration and aperture replay](measure.py) recovers the material probabilities at all 120 signed charts and the two formed routes from the charged operator comparison. Release 20261203-electric-seams-v1, Level 202 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, complete releases manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.

## Consequence for the horizon argument

For the [fixed screen inference](../static_cap/README.md) one would need to establish which public information belongs to the physical horizon of the same observers. If this comparison exhausted their information, the proposed amount could not be attained. A supplementary classical report, even correlated with the outputs, would need at least 0.001218 nats per owner in log alphabet on the independent branch. This follows by charging a separate copy of the decoder budget for every possible report. Additional coherent operations, earlier histories, intermediate electric readings and further grants may change the conclusion. Neither that exhaustion premise nor the physical clock and area calibration follows here. No rate of expansion was used to choose the instrument.

## Replay

From the research repository with NumPy, SciPy, SymPy and mpmath run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/quantum_return
m=model.candidate_laws.reciprocal_seam.openwave.row_28.quantum_return
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B -m "$m.measure" | diff - "$d/readings.json"
python3 -B -m "$m.rate" | diff - "$d/ceilings.json"
python3 -B -m unittest -v "$m.test_return"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Return.lean")
~~~
