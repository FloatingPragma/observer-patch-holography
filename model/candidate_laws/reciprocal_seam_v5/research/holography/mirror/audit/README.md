# What the central detector determines

**2a · Exact observer comparison.** On the [registered five stations](../sites.json) use $F_-,A_2,C,A_1,F_+$ in order. Start with $C$ vacant. The other stations are vacant or carry neutral label 4, all four links are zero, and the exterior is fixed. Use the [v5 release](../../../../SPEC.md#release-and-detection) with no intermediate marks. A return is the four consecutive contacts from left to right. The observer at $C$ counts two continuing contacts per return. Read its terminal occupancy on a fresh copy at each stop. The comparison is between the resulting probabilities for a common preparation. No trajectory on a single trial is inferred.

[Exact replay](exact.py) · [Integer ranks](ranks.json) · [Registered-law check](test_exact.py)

## Result

Entries include the known unit effect. Subtract one to count independent parameters of normalized preparations. The middle column counts all allowed Hermitian components within the stated blocks. Fixed return means every nonnegative stop, with the first saturating horizon in parentheses.

| Preparation at the four arm sites | Components | Fixed return | With three extra settings |
|---|---:|---:|---:|
| At most one per arm, separate arm-number blocks | 25 | 25 (24) | 25 |
| Exactly one overall, coherent across arms | 16 | 14 (13) | 16 |
| At most one per arm, coherent within total number | 33 | 30 (29) | 33 |
| At most two overall, coherent within total number | 53 | 49 (48) | 52 |
| Arbitrary occupancy, coherent within total number | 70 | 57 (56) | 60 |

On the first family the algebra is $(\mathbb C\oplus M_2)\otimes(\mathbb C\oplus M_2)$. The unit and the first 24 stops determine **every joint arm effect**, including entangled preparations within the two-particle cross-arm block. This claim assumes the preparation promise. Each return and the detector conserve total neutral count. Phases between different total counts are invisible even if allowed in the input.

**First failure and minimal repair.** With coherent transfer between arms, the two orthogonal one-particle launches
$$
 (|F_-\rangle-|A_1\rangle)/\sqrt2,
 \qquad (|A_2\rangle-|F_+\rangle)/\sqrt2
$$
give identical central comparisons at every return. Both give $1/16$ at the first. Changing the minus to plus on just the first launch gives $9/16$, so some inter-arm coherence is visible. Even access to every intermediate stop on fresh copies does not raise the ranks. At each stop only the placement after the first central contact can give a new reading, and its whole sequence is included in the audit.

On three further copies or cohorts first apply one unmarked isolated $F_-\text{–}A_2$ exchange, then perform respectively one, two or three ordinary returns. At one return the witness probabilities become $1/8$ and zero. These three binary settings complete the rank 33 family. Each binary probability adds at most one scalar, proving minimality among additional binary settings after the full fixed sequence. The extra contact is a separate preparation. The arithmetic predicts these comparisons without claiming they were archived.

## Integer certificate and all-time bounds

Use bit weights $1,2,4,8,16$ in station order. On this neutral sector an active contact with swap $S$ has unitary $U=(1-i)I/2+(1+i)S/2$. Pull an effect back exactly by
$$
 2U^* E U=E+SES+i(ES-SE).
$$
The omitted power of two rescales each row. The program keeps real and imaginary integer matrices, projects only after the complete recurrence, and stores each real diagonal and both components of each allowed upper-triangle entry. These coordinates are faithful for the restricted Hermitian effects. FLINT computes exact rational ranks. The registered evolution is checked separately on real and imaginary superpositions.

Before restricting the inputs, the unit and central effects through returns 76 and 77 both span dimension 78 in the full number-preserving algebra. Their spans are nested and therefore coincide. Return conjugation sends the shorter list into this space. This proves invariance and saturation for all later returns, including after restriction. For partial stops start instead with the central occupation pulled back through the first two contacts. The second sequence also has full ranks 78 at both horizons. Combining both saturated sequences leaves each restricted rank unchanged. The two witness preparations agree through the certified horizon of the fixed sequence.

**Largest tested instrument class.** Allow any finite sequence of the four adjacent neutral exchanges, any repetitions and permutations, and the same sharp terminal detector. Start with the unit and returns zero through eleven. Enlarge the span by every one-contact pullback, retaining the original rows. Full dimensions are $13,59,89,89$. Equality closes the span under all four operations, so this bounds every such product. Upon restricting to $C$ empty its dimension is exactly 60. The fixed sequence with the three extra settings attains all 60. Thus ten of the 70 number-preserving components remain inaccessible even under arbitrary such schedules. Intermediate observations, nonzero link phases, new reference systems and other detectors are outside this bound.

## Replay

Use the research repository root, NumPy and python-flint, plus the registered law's dependencies and pytest for the checks.

```sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/mirror/audit
python -B "$d/exact.py" --check
python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
```
