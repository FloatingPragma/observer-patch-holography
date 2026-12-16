# A near miss when one holder counts odd answers

**Exactly two ways of grouping the eight joint histories pass the first tests for a positive spatial weighting.** Both give a ratio of 1.00498134 where the equal-step enclosing ball requires at most one. The narrow margin has an exact integer check.

[Enumeration](live_partitions.py) · [Counts and surviving reports](live_partitions.json) · [Independent calculation](test_live_partitions.py) · [Measured protocol](live_overlap.md)

## 2a · Which record does the observer retain?

Use the [same single-copy experiment](live_overlap.md) on 1235. The signs in order are 23,12,34. Write 0 for even, 1 for odd. At the uniform reference the eight probabilities are (13,6,6,3,7,2,2,1)/40. The holders can agree on any deterministic function of those three records. Include every trial. The first sign is measured before B, the other two after one continuing write. Reading 45 and throwing away its answer is a [different intervention](live_bit.md).

Compare first derivatives at the uniform reference. Normalize F and R by dividing out C=1/2048. Both then carry two units of total exchange. The [hidden controls](regional_null.md) U and V₀ leave the entire exchange and pressure profiles unchanged. The complete eight-outcome entropy has nonzero slope on V₀ although the two-sign distribution seen by each holder is unchanged there.

For a grouping into bins of blank probability m/40, the slope is minus the sum of the bin probability changes times ln m. The common ln 40 drops out. The checker uses exact dyadic effects and four independent integer changes, verifies exterior agreement at both cuts, groups prime exponents to test exact zero and uses 128-bit interval logarithms for strict signs.

| Successive requirement | Reports left |
|---|---:|
| All partitions of eight answers | 4140 |
| Both hidden slopes vanish | 58 |
| At least one other slope survives | 53 |
| F strictly positive | 23 |
| F ≤ 2R as required by any common nonnegative site weights | 2 |
| R ≤ F as required at the proposed centres | 0 |

## 2b · Why the difference matters

The simpler surviving report counts the odd answers at holder 3, on 23 and 34. The other report gives the same three rates on this whole family. For it, count the 34 sign after a first even answer and use the 12 sign instead after first odd. The second odd probability given first odd is 1/4 on both sides by the projector identity.

| Number of odd answers | 0 | 1 | 2 |
|---|---:|---:|---:|
| Blank, out of 40 | 19 | 18 | 3 |
| F change divided by C | −7/2 | 7/2 | 0 |
| R change divided by C | 5/8 | −3/4 | 1/8 |

With l=ln(19/18), the slopes divided by C are 7l/2 and (ln 6−5l)/8. The second exceeds the first precisely because **6·18³³ > 19³³**. By the [shifted aperture prediction](profile_area.md) on 1235 the two ratios R/F for equal steps at t=(radius/step)²>7 are (4t−8)/(4t−8)=1 about holder 2 and (4t−5)/(4t−2)<1 about holder 3. The opposite centres give the same bounds. A change in a common positive gain cannot resolve this mismatch.

At the tested contrast C the measured mean blank-score differences are separated by just over 4.60×10⁻⁷ nats. Absolute uncertainty below 2.30×10⁻⁷ on **each contrast** preserves the predicted ordering. At holder 3, an independently fixed t=8 instead predicts R=.9 F, giving a discrepancy above 9.70×10⁻⁶ nats. No experimental precision of that size is assumed. Use the reference scores or controlled derivatives, since finite entropy differences also depend on the second-order remainder.

The exclusion concerns first-order entropy of a deterministic function of this fixed three-sign protocol. Other instruments, unequal steps, an independently determined edge correction, or variations of the regional reference require their own comparisons. The calibrated combination of local readouts still weighs the source.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.live_partitions` from RER.
