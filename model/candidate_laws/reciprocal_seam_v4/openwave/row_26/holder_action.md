# Which local change of the sweep measures energy?

**At 290, a common shift of two neighbouring arguments of the [sweep action](action_probe.md) measures the full local score.** A shift on the outward pass gives the score before A. A shift on the return pass gives the next score, after A. Their mean and signed difference give the local energy and flux on every input. A finite test at 290 gives marker frequencies **1/8 and 1/6** on two preparations with identical active contact costs there.

[Experiment](holder_action.py) · [Record](holder_action.json) · [Polynomial check](test_holder_action.py) · [Comparison with active duration alone](lapse_action.md)

## 2a · A detector that separates the two changes

Use the [six-holder guide](six_radii.md) with the same fixed exterior and equal-charge colours. This is a simulated follow-up on release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Index 288–291–290–481–483–480 from 0. A serves 12,34 and B serves 01,23,45. Every holder counts continuing records, including waits. Subtract the common electric term.

Prepare the dephased or outer marker ensemble on fresh copies. Both are stationary through each layer. At 290 the active odd rates on 12 then 23 are 1/6 on both arms. Thus any linear variation of just those two active durations gives identical mean phase derivatives. The [one-visit experiment](one_visit.md) predicts local energy 1/2 or 7/12 from the same preparations. The difference comes from the unprobed comparison between 291 and 481.

On separate copies measure whether 290 receives the marker after the following sequences. Count every trial. The last two are supplied terminal instruments, with selected addresses and holds. They can be aligned in nine apparatus slots by padding with holds.

| Sequence in time order | Dephased | Outer |
|---|---:|---:|
| Ordinary A then B | 1/6 | 1/6 |
| Omit the two active turns involving 290, leaving 34,01,45 | 1/6 | 1/6 |
| Inverse 23, then 34, inverse 12, then 01 and 45 | 1/6 | 1/8 |

An inverse uses three ordinary half turns on that pair. The last line is the finite setting x=y=−1 derived below. Errors below 1/48 per rate separate its two predictions. This discrimination tests the local action construction. It does not measure a gravitational time delay. A single terminal frequency also fails as a universal energy meter. For example the inner arm returns 1/6 there with energy 2/3.

## 1 · The local identity before any choice of preparation

Write S for the exchange of a pair, P=(I−S)/2 and

    R(z) = (I+izS)/(1+iz) = exp(−2i atan(z) P).

R(1) is the registered half turn T. In the [double pass](stationary_action.md) the auxiliary factors are Sₐⱼ+i z I. At the sweep endpoint z alternates 1,0,… on the increasing pass and 0,1,… in order of increasing address on the return pass. For j=2 or 4 take the two consecutive factors at j,j+1. Add x to both their arguments on the increasing pass, y to both on the return pass. The alternating difference on that pair stays fixed. Write a for link (j−1,j), b for (j,j+1), and A₀,B₀ for the remaining turns after removing a,b from A,B respectively.

After tracing the auxiliary index and dividing by the common-colour scalar, the **exact finite operation** in right-to-left product order is

    U(x,y) = B₀ Rₐ(y) Rᵦ(1+y) A₀ Rᵦ(x) Rₐ(1+x).

To check this, allow four independent increments. Replace R by the numerator I+izS in every factor, including the unchanged turns. Multiply by 3+i. This polynomial agrees with the undivided trace on every permutation coefficient at all sixteen choices of increments 0 and −1. Both are separately affine in each increment, proving the identity for every real setting. The check uses Gaussian integers with at most 2¹² terms of magnitude at most three per coefficient. Each scalar denominator 1+iz is nonzero for real z. Thus a change on this one pair stays unitary after normalization. No assertion of commutation between different settings is needed.

At zero variation U=F=BA. The generator iR†R′ is 2P/(1+z²). Thus the two derivatives are

    i F† ∂ₓU = Pₐ + 2 Tₐ† Pᵦ Tₐ,
    i F† ∂ᵧU = A† (Pᵦ + 2 Tᵦ† Pₐ Tᵦ) A.

These are precisely the [ordered local scores](stress_balance.md) q and q′ before and after one visit. In particular the factor two on the idle neighbouring comparison follows from evaluating the same derivative at 0 and 1. For holder 0 the check directly differentiates the normalized traced polynomial at the two settings separately. This gives 2P₀₁ and 2A†P₀₁A. The entire unperturbed polynomial is invariant under reversal of the six addresses, as verified coefficient by coefficient. Use the reversed orientation for holders 1,3,5. The finite interior circuit formula is not used at either end.

Setting x=y=λ/2 gives derivative E=(q+q′)/2. Setting x=−y=σλ/2 gives the flux σ(q−q′)/2, where σ is positive for even j and negative for odd j, the matching sign in the local balance. Together with the active odd reading d this gives the longitudinal pressure E−2d. For marker amplitudes (|1⟩±i|3⟩)/√2, the 290 flux is 0 and 1/2 respectively. The [three-stop comparison](test_three_stops.py) reads the initial scores on those same moving preparations.

## How much freedom remains in the outward derivative?

Allow independent multipliers on the eight distinct terms of the six outward scores. Count each shared active contribution twice with one multiplier. In order use twice the odd rates on 01,12,34,45, followed by twice the odd rate on 01 after 12, 23 after 12, 23 after 34, and 45 after 34. These last four comparisons use isolated terminal turns. Require the sum to be conserved from release to one full sweep later.

Launch a sharp marker at each of 0 through 4, then the normalized real sums 0+1 and 1+2. For each row record the eight changes across the sweep. Their sum vanishes in every row and the determinant of the first seven columns after multiplying by 16 is −4194304. The calculation uses exact dyadic rates and an integer determinant. Thus the only surviving multipliers are all equal. The [full action identity](action_probe.md) verifies conservation for that common choice on all colour inputs. This argument concerns total conservation in the stated linear family. It cannot distinguish redistributions of one shared contribution between its two endpoints.

The finite settings alone would allow a reparametrization R(g(z)) with g(z)=z+εz(z²−1). It agrees at 0 and ±1 but changes the ratio of the idle derivative to the active derivative to 2(1−ε)/(1+2ε) for small ε. The conservation test excludes that relative change within the stated family. It supplies no independent length or clock unit.

## 2b · Limits of the clock interpretation

The registered turns supply the two finite settings and the observer comparison. The continuous transfer parameter and the choice to vary a local pair are constructions of the effective action. The calculation identifies a variation with the full longitudinal energy response, including its pressure contribution. It does not show that a change in proper time in a shared metric acts by this variation. Different clock calibrations, simultaneous variations on many pairs, transverse stress and the fixed-volume premise remain to be tested.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.holder_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_holder_action"
~~~
