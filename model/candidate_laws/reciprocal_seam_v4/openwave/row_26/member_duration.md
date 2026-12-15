# A conserved response to the duration of both visits

**One neutral placement has zero first-sweep excess and a recurring response near .05 radians per matched count.** On this guide three sharp placement comparisons with an intact reference suffice to predict the conserved response of every coherent combination. Two held phase settings distinguish the prediction from the price in the second sweep alone.

[Full complex matrices](member_duration.json) · [Calculation](member_duration.py) · [Independent checks](test_member_duration.py) · [Finite action](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) · [Three-home inversion](PriceReadout.lean)

## 2a · What the holders measure

Use Level 202 group **4077605815**, radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. In order 0…5 the offsets are 1359201938, 1359201939, 1359201950, 1359203431, 1359201945, 1359203430. The archive supplies the placement and relative priorities. These are simulated follow-ups with supplied enrollment, matched preparations, unchanged exterior within each field panel and the [prescribed fields](member_correlation.md). Count continuing local records including waits. A serves 02 and 45. B serves 01,24,35. One sweep is A then B.

Compare intact with one upper replaced by a vacancy at 0, 2 or 3. Use fresh copies for every terminal comparison. At the chosen visit read the squared fields on all links and the odd rates of active flux-dressed exchanges. Use separate copies if necessary. The [registered generator](../../SPEC.md#switching-contacts) reads

    H = Σ E²/108 + (π/2) Σ active odd probabilities.

Choose A or B with equal probability and stop just before it, propagating through every earlier visit without a probe. Retain every result. Subtract the mean on intact copies with the same timing. D uses the first sweep and next uses the second. To read the conserved P, first wait a random number of complete sweeps as described below.

| Field | Placement | D | Next | P |
|---|---:|---:|---:|---:|
| 0 | 0 | .392699 | .329879 | .302183 |
| 0 | 2 | .392699 | .354180 | .313012 |
| 0 | 3 | 0 | .050006 | .049804 |
| −1 | 0 | .392699 | .331250 | .313016 |
| −1 | 2 | .392699 | .355761 | .325167 |
| −1 | 3 | 0 | .048567 | .054504 |

At launch 45 holds two identical lower labels. A vacancy at 3 misses the first active neutral pair 02 and the first strict contacts all see unlike charges. The [one-pass price](member_price.md) therefore has zero excess for this setting. Further exchanges can bring the neutral alternatives into contact. These readings include the electric term throughout, even on idle links. They use a mean per matched count, so the first column is half the excess summed over both visits.

## 1 · Which part of the action recurs?

Let A and B also denote the native visit unitaries. Multiply both exposures by d in U(d)=exp(−idH_B)exp(−idH_A). At d=1 use

    U=BA,     D=i U† ∂d U / 2=(H_A+A†H_B A)/2,
    P=Σλ Πλ D Πλ.

Here Πλ projects onto one whole equal-phase block of U. P commutes with U and agrees with D on every stationary input. This determines it uniquely by polarization in each block. It is also the infinite sweep average of D. The [receipt](member_duration.json) restricts each operator to the three launch slots and subtracts its intact mean times the identity. Conservation concerns the full sector before restriction. An evolved launch need not stay in the three slots.

For a finite detector draw four independent integers uniformly from 0…2047 and wait their sum, at most 8188 sweeps. For eigenvalues λ and μ the corresponding entry of D is multiplied by the fourth power of the mean of (μ/λ)ⁿ over one draw. Diagonal blocks survive unchanged. Repeated binary averaging in the full 60-word sector gives Frobenius distances from P below 4.1 × 10⁻⁷ on the two panels. This bounds absolute errors in normalized means and doubles for intact subtraction. We allow 10⁻⁵ for the excess. These are numerical checks with exact nominal controls. A separate eigensystem and geometric sum check the delay calculation. The smallest computed phase chord exceeds .0007. Experimental sampling, angle and timing errors are additional. The wait is a supplied detector schedule.

## A held phase test with no phase fit

The equal superposition of vacancy placements over the three upper slots represents the intact sector for these comparisons. More generally map each intact word to the equal superposition over its three available replacements. Each dressed swap carries that sum to the corresponding sum and fields ignore which neutral slot is vacant. Thus the map intertwines the generators and evolution. Its range and orthogonal complement are invariant. After subtracting intact, the three by three matrix K for P annihilates the uniform vector.

Both visit generators are real symmetric. Let Θ be complex conjugation followed by A†. It sends U to U† and D to (H_A+H_B)/2. This changes D by (H_B−U†H_B U)/2, whose restriction inside every equal-phase block vanishes. Since Θ preserves these blocks, it fixes P. On the launch subspace A is the neutral 02 turn up to a common phase. Consequently Θ sends slot 0 to (|0⟩−i|2⟩)/√2 and slot 2 to (|0⟩+i|2⟩)/√2 up to phases. These two held preparations must give the sharp readings at 0 and 2 respectively.

Write the three diagonals as a,b,c in order 0,2,3. The [row-sum inverse](PriceReadout.lean) gives real off-diagonal entries (c−a−b)/2 and cyclic permutations. The cyclic imaginary parts all equal (a−b)/2 by the held identity. The complete complex matrix follows. An error ε per excess on the three sharp settings costs at most 6ε on any predicted mean by the same bound, using b as the plus-phase prediction. The actual second-sweep operator U†DU misses both phase identities by over .005 on each panel. Absolute errors below .0025 per compared excess separate that control.

**2b · Scope.** This is a conserved response to a common variation of matched exposures, with a fixed field and switch programme. The detector does not establish that such a variation is a proper lapse, that a regional metric couples to the same source, or that switch and support work are closed. A shared scalar offset cancels from the excesses. These comparisons test a candidate source for the common stress premise.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.member_duration"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_member_duration"
~~~
