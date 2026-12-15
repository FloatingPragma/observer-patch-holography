# Do three nearby records measure the conserved response?

**One change of preparation raises all five contact responses while lowering the entropy of every three-holder charge record after two sweeps.** Averaging over ages restores a time-reversal symmetry. Even then each tested register admits a variation with lower entropy and higher responses on all five contacts.

[Readings](member_regions.json) · [Calculation](member_regions.py) · [Independent tests](test_member_regions.py) · [Duration experiment](member_duration.md) · [Three-holder detector](face_meter.py)

## 2a · Same launches, two readings

Use Level 202 group 4077605815, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Number the six [enrolled homes](member_duration.md) from 0 to 5 in receipt order. A serves 02,45 and B serves 01,24,35. One sweep is A then B. Count continuing records including waits. Use the two supplied incoming fields separately, keeping the exterior fixed in each. These are simulated follow-ups.

In placement order 0,2,3 change one upper to a vacancy. Start with the equal mixture I/3 of the three placements. For a variation Δ supply I/3+tΔ, keeping the preparation label private. The common tilt Δ=diag(2,−1,−1) shifts probability towards 0. Use fresh copies for each terminal comparison, with no earlier probe.

* **Contact reading.** For each link e and each visit M measure the mean of hₑᴹ = Eₑ²/108 plus π/2 times the odd probability when active. Include the squared field on the waiting visit. Use separate copies for incompatible settings. Average over the two visits and then over sweep origins using the [conserved duration prescription](member_duration.md#1--which-part-of-the-action-recurs). Subtract the corresponding intact mean.
* **Regional reading.** For each of the 20 triples retain the ordered word of three lower flags, or resolve all three stock labels including vacancies. Count every outcome. Use the stop after two sweeps, then separately test the infinite uniform sweep-age average of the probabilities. Forget age before computing Shannon entropy in nats. This second calculation is a spectral limit. Applying a finite delay approximation to an entropy derivative would require its own error check.

### Why these are derivatives of one action

During each visit scale only hₑᴹ by 1+s, leaving all other terms unchanged. The electric term and its own active exchange must stay together. This combined term commutes with its layer because the other active contacts are disjoint and leave its field fixed. For U=BA the product rule gives the mean derivative per matched count,

    Dₑ = (i/2) U† ∂ₛU = (hₑᴬ+A†hₑᴮA)/2    at s=0.
    Pₑ = Σλ Πλ Dₑ Πλ.

Here Πλ projects onto the whole sweep eigenspace at λ. Pₑ commutes with U and retains every stationary mean. The sum equals the response to changing every exposure together. On the three launch slots use Pₑ for its restriction less the intact mean times identity. These are five components of the same virtual exposure test. No changed contact is needed to read the derivative.

There is a shorter detector on this group. Take one holder from each strict pair 01,24,35. After two sweeps compare all eight lower-flag frequencies to intact. Each of the eight choices of holders gives a rank-four response on the admitted launches. The [linear inversion](face_meter.py) recovers each Pₑ mean and their sum with operator residual below 10⁻¹¹. Absolute error 10⁻⁵ per **subtracted** frequency gives error below .000628 radians per count per inferred mean, assuming exact calibration. This ability to recover several prices from a histogram does not tell us what its entropy measures.

## Results and controls

The common tilt gives these slopes per unit t.

| Field | 02 | 45 | 01 | 24 | 35 | Range of two-sweep charge entropy slopes |
|---|---:|---:|---:|---:|---:|---:|
| 0 | .05410 | .05901 | .04313 | .04024 | .04507 | −.06399 to −.03134 |
| −1 | .03401 | .04611 | .05658 | .05290 | .05677 | −.02547 to −.00784 |

For a terminal word y let Fᵧ be its effect on the three slots, pᵧ=tr(Fᵧ)/3. The entropy slope is tr(MΔ) with M=−Σ log(pᵧ) Fᵧ over positive support. A zero probability at I/3 implies the whole positive effect vanishes. Normalization removes the constant part of the derivative.

**Time reversal.** Complex conjugation followed by A† preserves each sweep phase block and changes Dₑ by (hₑᴮ−U†hₑᴮU)/2, which vanishes inside each block. Thus each Pₑ predicts identical readings on |0⟩ and (|0⟩−i|2⟩)/√2, and on |2⟩ and (|0⟩+i|2⟩)/√2. Test the same equalities on M by comparing admixture slopes. Every two-sweep register fails at least one, even though six stock registers in either field have the same tilt sign as the contacts. Every averaged register passes. The computed sweep phases are simple, so the averaged word effects are diagonal in those same phase blocks before restriction.

**Test after averaging.** For each field, register and triple separately, subtract the trace part of each operator. Project M onto the cone of nonnegative linear combinations of the five Pₑ by numerical least squares. Take the negative residual normalized in Frobenius norm, add .002 times the common tilt, and keep the traceless Hermitian part. The resulting Δ is checked directly, independently of whether the optimizer found the closest point. Both I/3±Δ/6 are positive. Every contact slope exceeds .00005 while the chosen entropy slope is below −.001. Each comparison has its own witness. The [tests](test_member_regions.py) differentiate actual exposures and independently compute entropy differences on both sides of the reference. These numerical margins are slopes, without a sampling allowance.

## 2b · Scope for gravity

This excludes a fixed nonnegative combination of the five conserved duration responses for each tested entropy derivative on **all** admitted changes. It tests a candidate identification in [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L285-L301). The triples have no independent proper-ball calibration here. Sweep conservation does not establish covariant conservation of metric stress. A different regional register, a restricted physical preparation family, geometric work or a controlled finite-region correction would need a separate comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.member_regions"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_member_regions"
~~~
