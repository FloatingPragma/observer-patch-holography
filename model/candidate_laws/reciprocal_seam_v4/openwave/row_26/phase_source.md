# Which part of the action sets a clock?

**No single duration converts the local score Q into the six relative mode phases, even with arbitrary whole turns added.** The [central intervention](six_radii.md) has a more restricted calibration. Its change in mean sweep phase is π/12 radians at a score change of 1/3. On a larger stationary family, two local colour frequencies supply the missing correction.

[Expected readings](phase_source.json) · [Calculation](phase_source.py) · [Exact polynomial checks and controls](test_phase_source.py) · [Positive interpolation](action_probe.md)

The [full layer-stationary extension](stationary_action.md) uses [three frequencies](one_visit.md) on the entire six-holder three-colour sector. The two local corrections below apply under the weaker sweep stationarity on the one-marker sector.

## 2a · A clock comparison on observer 288

Use the six Level 4 holders 288–291–290–481–483–480 with one marker of colour 2 among five of colour 1, equal charge and fixed exterior. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the [same two matched layers](six_radii.md) and subtract the common electric phase. A sweep F takes two continuing records including waits. These are calculated follow-ups with supplied coherent launches and terminal analysers.

Write b for the uniform marker mode, v for any other unit mode with its component at 288 real and positive, and Fv=exp(−iθ)v. On separate copies prepare (b+zv)/√2 at z=1,i,−1,−i. At counts 0, 2 and 4 on fresh trials read the probability h of the marker at 288. Define

    Z = (h₁−h₋₁) + i(hᵢ−h₋ᵢ).

After k sweeps Z=2v₀ exp(ikθ)/√6. This measures the relative phase and predicts Z at count 4 by squaring its count-2 value and dividing by the count-0 value. Every trial counts. Replacing each turn by a full swap on the same matching changes the count-4 hit rate on the alternating launch z=1 from 0 to 1/3.

Let ξ=acos(1/4), ζ=acos(3/4). We label the two pairs of modes A and B independently of the contact layers. On other copies measure [the summed score Q](action_probe.md), the marker frequencies x at 288 and y at 291 just before the sweep, and the odd rates p on the five active links, in path order at their respective visits. Each p = 3−4 Pr(repeat) uses the [four-basis test](live_source.md). No earlier interrogation is made on those copies.

| Mode | θ in radians per sweep | Score q | Five active p | x | y |
|---|---:|---:|---|---:|---:|
| Uniform | 0 | 0 | all zero | 1/6 | 1/6 |
| A low, high | π/2 ∓ ξ | (5 ∓ √15)/2 | q(1,3,4,3,1)/30 | 1/3−q/15 | 1/6 |
| B low, high | π/2 ∓ ζ | (7 ∓ √7)/2 | q(1,1,0,1,1)/14 | 1/3−q/21 | 2q/21−1/6 |
| Alternating | π/2 | 4 | (1,0,1,0,1)/3 | 1/6 | 1/6 |

**No phase branch fixes a constant clock.** Let zⱼ be the measured Z₂/Z₀. If F were exp(−iτQ) up to a scalar, the ratios would give z_alt⁵/(z_A_low z_A_high)⁴=1 because 5·4=4·5. The observed product is **i**. Every |Z| exceeds .15. At absolute error ε=.001 per hit the phase error per Z is at most asin(2√2 ε/.15). Thus the total error in this comparison is below .5 radians, smaller than the π/2 discrepancy. This assumes the exact mode preparation and score eigenvalues, including the integer relation. Errors on the eigenvalues would require a bound on τ. The comparison rejects this generator for time translation. It leaves a response to a change in the metric possible.

## 1 · The phases of the positive continuation

On the one-marker space, direct multiplication of the local projectors and ordered turns gives

    Q = 2I − (1−i)F − (1+i)F†.

The [checks](test_phase_source.py) decompose D=2i(F−F†) by multiplying all factors D−jI except the desired one, j=0,1,3,4. They verify the four projector ranks 1,2,2,1 and the traces of Q on them, 0,5,7,4. Since D=4 sin θ on a mode, the two rank-two traces require opposite signs of cos θ in each pair. This proves the q column and distinct eigenlines. For each asserted observable entry linear in q, subtract that function of Q from the observable. The trace and the Q-weighted trace of the difference vanish in each block by exact dyadic arithmetic. These two equations fix both diagonal entries when the block has two distinct q values.

A phase inferred from the detector alone is modulo 2π. To check which lifts the [positive action](action_probe.md) uses, take its trace polynomial T and common scalar c on the full interval 0≤u≤1/2. Restrict to one marker and form

    H = i(T conjugate(c) − T† c).

Every Bernstein coefficient in 1−2u of degree 24 has the uniform vector in its kernel. The coefficient at the identity endpoint vanishes. For all 24 others the test deletes the last component, expands the Hermitian form into ten real coordinates and proves positive definiteness by integer leading principal minors. With the uniform direction null, every vector can be reduced to that five-component slice by subtracting a constant. Thus every nonuniform mode of T/c stays strictly in the lower half-plane for u>0. Polar normalization preserves its argument. Starting at identity this gives **exactly** the listed phases, without extra turns. Denote the resulting integrated generator by K.

## 2a · Recovering the mean action and testing a held measurement

For any preparation on this one-marker space stationary under F the six distinct multipliers force a mixture of the six modes. Write C=Σ p. The table and [pressure balance](stress_balance.md) give C=(⟨Q⟩−6o)/2 where o is the common end rate and sweep-mean pressure. Substitution on each mode proves

    ⟨K⟩ = (π/2) C + α (x−1/6) + β (y−1/6),
    α = 3π−2√15 ξ,       β = 3√7 ζ−√15 ξ.

This is the expectation of the integrated generator. A mixture need not have a single beat. For stationarity through each layer separately, the two matching reflections generate a transitive permutation group, forcing x=y=1/6. For the three changes of [the six-holder survey](six_radii.md) this gives

    Δ⟨K⟩ = π(2Δo+2Δm+Δi)/2 = π(Δ⟨Q⟩−6Δo)/4,

where Δo, Δm and Δi denote the outer, middle and inner odd-rate changes. The inner and even controls give ±π/12. At amplitude 1/128 on the [shared blank](fourth_signal.md) the inner change is π/1536 by linearity on that marker difference. There is no phase assignment here to an arbitrary four-colour correlation outside the marker space.

**Held comparison.** The uniform population is 2−6x−C by the same table. On fresh copies all six measure in the common plus/minus basis of the two occupied colours. Square the sum of the six signed answers. Its predicted mean is **28−72x−12C**. Indeed the mean square equals four plus twelve times the uniform population, by expanding the products of two signs on the marker space. The calculation sums all 64 outcomes independently.

**Matched control.** In the A pair assign signed coefficients (q_high,−q_low)/√15, in the B pair use (−q_high,q_low)/√7. Normalize the positive and negative parts separately to make two physical mixtures. The q-weighted sum vanishes in each pair of the difference. The mixtures match every active rate, every local energy, longitudinal flux and pressure, x and the held mean square. Yet y is .219336 versus .049991. Their mean actions are **1.105855 and .998917**. The two added frequencies together recover the missing distinction. Errors ε per repeat and local frequency cost at most (10π+|α|+|β|)ε per action. At ε=.001 the difference exceeds the two-arm error.

## 2b · Limits on gravity and mass

On the pressure-matched layer-stationary intervention the proportionality to Q follows from the actual sweep with the specified interpolation. It does not supply a duration in seconds or identify the interpolation derivative with a physical lapse. A common region, measured spatial strain and the metric coupling on the same comparisons are needed for [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293). The pressure correction and the two local terms concern equal-charge colour propagation. A transfer to charged moving matter needs a separate argument.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.phase_source"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase_source"
~~~
