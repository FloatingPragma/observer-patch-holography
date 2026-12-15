# Does fixing the total energy fix the regional source?

**No. The same measured total, wall forces and stationary mean pressures admit different assignments of energy to the central pair.** This ambiguity survives nonnegative energy at every site on the one-marker sector. A local measurement of work against a calibrated metric change could resolve it.

[Exact checks](test_pair_stress.py) · [Action and total](pair_ruler.md) · [Local balances](stress_balance.md) · [Regional measurements](six_radii.md)

## 2a · One additional comparison

Use the six holders 288–291–290–481–483–480 in that order, Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the one colour marker, equal charges and fixed exterior of the regional experiment. A visits 12,34 and B visits 01,23,45 in site indices. Count waits. At stop t on fresh copies, 290 and 481 can measure the central odd probability pₜ by matching colours in a common random basis as in the [phase experiment](strain_probe.md). No continuing trial carries a record of earlier colours.

Consider two ways to use these same reports. The first sets Xₜ=pₜ. The second sets Xₜ=2pₜ just before B and zero just before A. They are comparisons of ensemble means. Use three consecutive stops, beginning only where the previous reading is available. A report requiring the next stop can be assembled afterwards. It supplies no instantaneous local clock or influence from a later visit.

## 1 · An addition preserving the total and the balances

Number the seven faces from the left wall to the right wall. Set

    r = (0,0,−1,0,1,0,0),    h = (0,0,1/2,1,1/2,0,0),
    fᵢ = r_L−r_R,           f = (0,1,−1,−1,1,0),

where L,R enclose site i. Write x,y,z for X at t−1,t,t+1. Add λ times these terms to the energy q, momentum m, energy current J and momentum current K of the [path balance](stress_balance.md),

    δqᵢ = fᵢ (x+y)/2,          δmᵢ = (r_L+r_R)(y−x)/2,
    δJₑ = rₑ (z−x)/2,          δKₑ = hₑ (z−2y+x).

Since h_L−h_R=(r_L+r_R)/2, subtraction and addition at neighbouring times give

    δq′−δq = δJ_L−δJ_R,     δm′−δm = δK_L−δK_R,
    δm′+δm = δJ_L+δJ_R.

The total additions to energy and momentum vanish. Both boundary currents and forces stay fixed. These are identities for arbitrary X. They leave the normalized [one-marker charge](test_pair_noether.py) unchanged. They do change local stresses. In particular the original local relation q+q′−K_L−K_R=4p_active need not hold. The alternative does not preserve the original prescription tying m to the upcoming orientation either.

**Positivity and timing.** For X=p, a preparation stationary through both layers changes only the site energies. But with B next and the marker at site 4, site 2 has original score zero and the addition is −λ/8. This follows by undoing the previous A on that test vector. Positivity on every input excludes this choice for λ>0.

For the second choice the central odd probability is unchanged during B. Thus (x+y)/2=pₜ at either origin and the site addition is λ fᵢ pₜ. Now **0≤λ≤1 is exactly the interval for nonnegative site energies on every marker input**. The [test](test_pair_stress.py) checks the Hermitian matrices at λ=1 using integer coefficients of det(sI+4qᵢ). They are all nonnegative, ruling out a negative eigenvalue. At λ=0 the original scores sum positive projectors with positive weights. Convexity covers the interval. With B next, a marker at 3 forces λ≥0 at site 1. Applying the adjoint 23 turn to that launch gives p=1/2 and original site 2 score 1/2, forcing λ≤1. This is positivity before subtracting the blank. It imposes no relativistic energy condition on the fluxes.

On a layer-stationary preparation this second choice has δJ=0 and alternating δK. Its sweep-mean pressure is unchanged. A direct calibration of individual interior forces would distinguish it. Both constructions share the middle pair's reading with adjacent sites, including site 1 whose usual triple stops at 2. They require more support than that triple. Neither defeats the [conditional uniqueness theorem](stress_unique.md), which uses a sitewise trace on all inputs.

## 2b · Consequence for the gravity premise

For the inner minus dephased comparison, Δp=1/6. Both additions move the original central response outwards,

    Δq = (0,λ,1−λ,1−λ,λ,0)/6.

Apply the same regional weights 6(j²−xᵢ²)₊ at signed half-integer positions as in the [three-radius comparison](six_radii.md). The predicted matter contractions in those units become

    (3/2,15/2,35/2) − λ(9,24,24)/6.

The two inferred shell means are now 4−5λ/3 and 4. At λ=1 the equal-shell argument for a constant enclosed mass would lose its first equality. The measured entropy slopes stay exactly as before. The calculation changes an interpretation of the records. It changes no detector statistics and supplies no second measured metric stress.

**A separating measurement.** Compare the inner and middle contrasts in independently calibrated work against a lapse variation supported on the central pair. A shared gain cancels. The middle changes p₁₂ and p₃₄ by 1/12 with zero change in p₂₃, so the predicted inner-to-middle energy ratio is 2(1−λ). The original assignment gives 2. The displaced one at λ=1 gives zero. Whole-guide normalization cannot decide this comparison. A controlled duration change or ticket weight would first have to represent that proper metric variation. The distinction is the [independent action stress required in G2](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293). The test makes no claim about a full covariant action, the transverse components or fixed-volume stationarity.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_stress"
~~~
