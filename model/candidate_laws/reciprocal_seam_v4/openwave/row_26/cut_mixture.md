# Can one concealed launch produce the scalar reading?

**The cut and its gain are linear readings. The proposed scalar is not.** The same six homes can estimate its reciprocal from a two-copy sign comparison. They still need a physical delivery rule to interpret the inferred scalar as propagation.

[Calculated comparisons](cut_mixture.json) · [Reader](cut_mixture.py) · [Tests](test_cut_mixture.py) · [Conditional metric](../row_28/affine_patch.md)

## 2a · A concealed choice with fixed gain

Use [group 4077605815](response_ranges.md), release `20261203-electric-seams-v1`, Level 202 radius 13,952, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Use matched copies with the same exterior in each panel. These are simulated follow-ups. The two triples 0,2,3 and 1,4,5 each reconstruct X=(m,r) from the eight lower-word probabilities at four continuing records. In the two-mode basis m=tr K and r contains the three Pauli means. For a unit vector n,

    h_X(n) = m − r·n = tr[K(I−n·σ)].

It is twice a projected probability with misses included. The instrument can estimate it by linear scoring of the word frequencies. A separate [duration calibration](member_duration.md) gives P and A(X)=tr(PK). With a<b its eigenvalues and n along its high-price Pauli direction,

    A(X) = [a h_X(n) + b h_X(−n)]/2.

The two gains are positive. The reader checks this formula on seven settings in both fields. It does not infer a proper clock from the score.

Use an unreported draw of [twinA or twinB](action_frame.md) with probability λ of twinA. Then m=1 and r=(2λ−1)(3/5)(1,1,0)/√2. Both choices give the same A, .33250003 or .34634376 radians per record depending on the field. Its spatial covector has equal and opposite first two components by the measured time-reversal symmetry. Take an independent reference Y at r=0, either `centre` with m=2/3 or `diluted` with m=1/3.

## Test the proposed response before interpreting it

Let τ=m_X−m_Y, D=|r_X−r_Y|² and γ be the common positive frequency regulator in cut units. Integrating the proposed [scalar comparison](field_shape.md) over the unit sphere, after factoring out A(X)A(Y), gives

    C = ½ ∫₋₁¹ [γ+i(τ−u√D)]⁻² du = 1 / [(γ+iτ)² + D].

Here γ=1 gives the exponentially filtered comparison. At γ=0 use only the strictly timelike diluted test, where τ=2/3 and every difference of cuts is at least 1/15. No distributional limit through a zero delay is taken.

| Reference | γ | Magnitude of midpoint discrepancy in C |
|---|---:|---:|
| Centre | 1 | .228864 |
| Diluted | 1 | .154092 |
| Diluted | 0 | 9.592105 |

Any fixed one-copy measurement with a fixed reference and scoring rule gives the average of the two endpoint means at λ=1/2. The scalar instead uses the *averaged cut*. Both endpoints give D=9/25 and the midpoint D=0. Even normalizing by a positive detection rate cannot rescue a ratio of two affine means whose endpoint ratios agree. In fact any unconditional fixed finite-copy mean is polynomial in λ on independent launches. Multiplying that polynomial by the nonconstant quadratic denominator cannot give a nonzero constant throughout the interval.

For the timelike test the endpoint is −225/19 and the midpoint −9/4. After multiplying by A(X)A(Y) the discrepancy exceeds .35 in both fields. Absolute errors below .17 per predicted reading, including calibration, suffice to separate the midpoint from the endpoint average. These are required tolerances. There are no measured travel times or field amplitudes in the receipt.

## A positive comparison with a control

Use the [two neutral registers](neutral_collision.md) at preparation. This separate apparatus replaces the lower labels, uses its own matched exterior and requires independent copies, booked staging and calibrated signs. Pair 0 with 1, 2 with 4, and 3 with 5. Take the product of all three exchange signs. The product swaps the entire registers. Here both lie entirely in the two-mode subspace, so its mean t gives

    t = tr(K²) = (1+D)/2,       C⁻¹ = (γ+iτ)² + 2t − 1.

This identity uses m_X=1 and r_Y=0. No finite-copy implementation of a field is needed to **estimate** C by inverting an ensemble mean. At absolute error .0001 on t and exact timing, the timelike error on C is below .029, by bounding both denominators with 19/225 and 19/225−.0002.

On the concealed midpoint, **independent** draws give t=.50. Reuse one hidden choice on both registers and t=.68. Every individual register has the same marginal in these two experiments. This control distinguishes the required independent deployment by a measured sign. Repetition without control of the shared choice would give the endpoint answer.

**2b · Scope.** The result limits a fixed per-launch interpretation of the conformal response. A collective estimate, a probe physically controlled by earlier calibration records, and a genuinely delivered field are different experiments. The latter two need their own identification of settings, delays and response. Neither the affine score nor the inverse estimate establishes a physical stress or curvature.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.cut_mixture"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cut_mixture"
~~~
