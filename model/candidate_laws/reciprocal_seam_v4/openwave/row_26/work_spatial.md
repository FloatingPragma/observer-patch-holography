# Does spatial translation give the measured pressure?

**Yes for the mean pressure on each stationary one-marker preparation, including both reflecting walls.** A moving launch exposes an extra current. Two launches have wave momentum 1, yet their signed score totals are 1/2 and 3/2. A colour comparison by 291 and 481 measures exactly the missing difference.

[Wave action](pair_ruler.md) · [Temporal current](pair_flux.md) · [Score balance](pair_pressure.md) · [Pressure pulse](work_metric.md) · [Exact tests](test_work_spatial.py)

## 1 · Spatial current of the wave

Use zₜ = exp(−iπt/4) uₜ where u is the measured marker amplitude in the common colour phase convention. Extend z evenly across the two outer faces, so z₋₁ = z₀ and z₋₂ = z₁ at the left. Set

    wᵢ = (zᵢ₊₁ − zᵢ₋₁)/2.

Both z and w solve zᵢ(t+1)+zᵢ(t−1) = (zᵢ₊₁(t)+zᵢ₋₁(t))/√2 on the extended path. The spatial difference commutes with this equation and is skew on the periodic doubled path. Thus it generates an infinitesimal symmetry there. On the original interval w is odd across the walls. Translation has a boundary term.

With prime meaning one visit later, define the interval momentum and rightward momentum flux

    Mᵢ(t) = √2 Re[conj(zᵢ) wᵢ′ − conj(zᵢ′) wᵢ],
    Pᵢ,ᵢ₊₁(t) = Re[conj(zᵢ₊₁) wᵢ − conj(zᵢ) wᵢ₊₁].

Subtract the two wave equations after pairing each with the other field. This gives

    Mᵢ(t)−Mᵢ(t−1) = P_left(t)−P_right(t).

At an end e with neighbour b, P_wall = |uₑ|² − Re[conj(uₑ)u_b]. It can be nonzero even though the energy flux through the wall vanishes. Using even reflection on w would lose this force.

**Normalization.** In the [temporal Wronskian](pair_flux.md) convention use the negative centred spatial difference for the variation, giving the signs above. The temporal variation there is a full difference of unrotated amplitudes. Here the spatial difference has a factor 1/2. Omitting it doubles both M and P. The stationary comparison fixes the relative factor for agreement in score units. It does not turn the two variations into translations by measured proper lengths and times.

## 2a · Stationary reading and a moving control

Use Level 4 holders 288–291–290–481–483–480 numbered 0 through 5, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior and equal charges fixed, stripping the common electric phase. A serves 12 and 34, B serves 01, 23 and 45. Count a continuing record per visit including waits. These are calculated follow-ups on fresh preparations.

Write p_ab for the mean of |u_a−u_b|²/2. On the [stationary arms](six_radii.md) the marker occupations are equal. Expanding P on a face i,i+1 gives

    mean Pᵢ,ᵢ₊₁ = (pᵢ₋₁,ᵢ₊₁ + pᵢ,ᵢ₊₂)/2.

Use the even extension for the p readings. Every neighbour pair across a site is consecutive on the cyclic preparation list, so these rates equal the same number, including p₀₁ and p₄₅. This is exactly the two-visit [pulse reading S](work_metric.md). Each face P also agrees with the mean of the two K readings of the [balance rule](pair_pressure.md). The mean wave momentum is zero.

Now supply (|1⟩ ± i|3⟩)/√2 in address notation, just before A. On one set of copies 291 reads X and 481 reads Y on colours 1,2. On another set use the [four-basis local comparisons](pair_extension.md) to infer the signed score m. The wave prediction uses the first A impulse on each launch. Keep the phase sign until after taking products.

| Launch | Mean XY | ΣM | Σm | ΣM−Σm |
|---|---:|---:|---:|---:|
| +i | 1 | 1 | 1/2 | 1/2 |
| −i | −1 | 1 | 3/2 | −1/2 |

Errors below 1/2 on the mean product separate the two inferred corrections from zero. Both exterior faces have vanishing momentum correction at this A origin. Thus a boundary redistribution with zero outer terms cannot suffice. The [test](test_work_spatial.py) computes the colour-rate comparison on the full three-colour register.

## 1 · Conversion at every site, including moving inputs

Use the following quantities on each marker launch and average the quadratic expressions for mixtures. Put

    Iᵢ = Im[conj(uᵢ₋₁)uᵢ₊₁].

This is half the XY mean on those two sites. It has its own balance. Continue the matching through both ends, so an outer face counts as active when the end waits. On a face between L and R let Δ denote the change across the visit and set

| Face | Current C of I | Correction H |
|---|---:|---:|
| Active | 0 | −p_LR |
| Inactive | ΔI_R = −ΔI_L | p_LR + P_LR |

At an outer face use only the formula for the existing site in C and put p_LR = 0. For an internal inactive face the two ordered pairs of amplitudes (u_{L−1},u_L) and (u_R,u_{R+1}) undergo the same turn. A repeated end entry is unchanged. Their inner product is preserved, giving Δ(I_L+I_R)=0. Thus ΔIᵢ = C_left−C_right. This conservation uses the actual one-step rule, beyond the second-order wave equation.

The exact conversion at the beginning of the visit is

    Mᵢ(t) = mᵢ(t) + Iᵢ(t) + H_left(t) − H_right(t),
    P_face(t+1) = K_face(t) + C_face(t) + H_face(t+1) − H_face(t).

For a direct check take a site with active neighbour on the right. Call the amplitudes at i−2,i−1,i,i+1 respectively a,b,c,d. Write v = [(1−i)c+(1+i)d]/2 for the new unrotated amplitude at i. Here the letter i in complex factors denotes the imaginary unit. The [ordered formula](pair_flux.md) gives mᵢ = −p_cd − |v−b|², writing p_cd for |c−d|²/2. Substituting in both sides of the first identity gives

    (|c|²−|d|² + Re[conj(b)d−conj(c)a])/2 + Im[conj(c)d+conj(b)c].

Reflection reverses the momenta and interchanges the faces. The repeated ghost values include a wait. The three balance equations now fix the second identity up to a constant across faces. At a waiting left end K, C and H vanish and H′ = P′. At a turning left end H = P and H′ = 0. Directly on 01, P′+P = 2p₀₁ + ΔI₀ and K = 2p₀₁. This fixes the constant to zero. The right end gives the reflected check. All identities are tested as exact dyadic matrices at both origins for lengths 2,3,4,5,6 and 13.

**2b · Scope.** Removing the independently measurable current (I,C) and the local correction H gives the balance stress on the physical one-marker solutions. The spatial symmetry alone does not select that subtraction. Neither this agreement nor the temporal current proves how a variation of proper geometry couples to a source. The [scalar work test](work_metric.md) applies separately.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work_spatial"
~~~
