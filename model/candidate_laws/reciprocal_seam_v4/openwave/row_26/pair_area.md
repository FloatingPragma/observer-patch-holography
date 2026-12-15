# Does the measured wave action fix transverse area?

**Even at fixed tube volume and mass coefficient, the same readings allow the end area to increase or decrease.** An independent profile of relative clock rates would remove this ambiguity within the specified tube model, given one more condition on how the two ends are related.

[Reconstructed action](pair_ruler.md) · [Impulse records](pair_ruler.json) · [Local current](pair_flux.md) · [Finite tests](test_pair_area.py)

## 2a · Keep the measured field fixed

Use the Level 4 comparison on 288–291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The calculated one-marker impulses give the measured field z after removing the common phase convention, with one continuing record per step including waits. Keep all six launch columns, including the first-step rule. The action has unit kinetic coefficient, spring g=1/√2 on each edge and potential v=2(1−g) at each site. Its spatial matrix is

    H = v I + g D,     (Dr)ᵢ = Σⱼ adjacent to i (rᵢ−rⱼ).

Only one neighbour contributes at an end. The controls below are alternative interpretations of those same signals. The preparation and raw colour readout stay fixed.

## 2b · A conditional tube interpretation

Supply a static tube with transverse area Aᵢ, proper cell length Lᵢ, lapse Nᵢ and a common positive mass parameter μ. All coefficients are in fixed units. Suppose the geometric scalar φ and the measured field are related by zᵢ=rᵢφᵢ with unknown positive, time-independent gains rᵢ. These are field factors, not radii. Test the discretization

    Kᵢ=Aᵢ Lᵢ/Nᵢ,     Gᵢ=Aᵢ Nᵢ/Lᵢ,     Vᵢ=Aᵢ Nᵢ Lᵢ μ².

Use K on time differences, V on the local field, and the geometric mean √(GᵢGⱼ) on each spatial difference. Substituting z into the observed action fixes precisely

    Kᵢ=rᵢ²,     √(GᵢGⱼ)=g rᵢrⱼ,     Vᵢ=v rᵢ² + g rᵢ(Dr)ᵢ.

The last term comes from expanding each |rᵢφᵢ−rⱼφⱼ|² and subtracting rᵢrⱼ|φᵢ−φⱼ|². Dropping this diagonal term would give the wrong lapse. Wherever v+g(Dr)ᵢ/rᵢ>0 one solution is

    Nᵢ²=[v+g(Dr)ᵢ/rᵢ]/μ²,     Aᵢ=√g rᵢ²,     Lᵢ=Nᵢ/√g.

Thus even Lᵢ/Nᵢ is unchanged. The local time pairing of two fields carries Kᵢ and the spatial pairing carries √(GᵢGⱼ), cancelling exactly the inverse gains on φ in the [wave current](pair_flux.md). Reading that current does not calibrate r.

### Either sign at the same volume

Set μ²=v and take R=(1,1,1+ε,1+ε,1,1) in path order. Use r=C R. The two end lapses are one. Inward from either end the next two lapses are

    N₁=√(1−gε/v),     N₂=√(1+gε/[v(1+ε)]).

Choose C²=6/Σᵢ Rᵢ²Nᵢ. This fixes the discrete tube volume Σᵢ AᵢLᵢ=6. The end area relative to its ε=0 value is C². Its log derivative at zero is −2/3 since the first-order lapse terms cancel.

| ε | Next lapse | Inner lapse | Relative end area |
|---:|---:|---:|---:|
| −.1 | 1.058636 | .930525 | 1.066719 |
| 0 | 1 | 1 | 1 |
| +.1 | .937704 | 1.053441 | .933891 |

The [test](test_pair_area.py) transforms the first two frames of every launch, propagates φ with the tube coefficients and converts it back to predict all remaining frames through count eight within 2×10⁻¹⁴. This numerical tolerance checks the exact identity. Even perfect impulse data cannot choose between these profiles. A separate comparison of 291's lapse relative to 288 with absolute error below .029 would distinguish all three synthetic settings.

### What independent clock readings would fix

If the six lapses are known in a specified time unit, set W=diag(Nᵢ²). Even with μ unknown the required profile solves

    H r = μ² W r,      rᵢ>0.

Minimize xᵀHx/(xᵀWx). Taking absolute values cannot increase the edge terms, so a minimizer can be nonnegative. A zero entry in its eigenvalue equation forces all neighbours to vanish, impossible on the connected path. Conversely every positive solution satisfies

    xᵀ(H−μ²W)x = g Σ_edges i,j rᵢrⱼ (xᵢ/rᵢ−xⱼ/rⱼ)².

Thus μ² is the simple lowest eigenvalue and r is unique up to a common scale. Uniform lapse forces constant r. An independent volume fixes the remaining factor through Σᵢ Nᵢ rᵢ². If only relative lapses are supplied, multiplying every N by a positive constant a divides μ by a and divides every area at fixed volume by a. Dimensionless area ratios survive.

One edge ambiguity remains. Every positive solution for the site springs has Gᵢ=g rᵢ² t^σᵢ with t>0 and σ alternating +1,−1 from the first end. This multiplies areas by t^(σᵢ/2) and lengths by its inverse. At t=1.44 the first area grows by 20% with exactly the same clocks, volume and wave coefficients. Knowing one site spring fixes t. Alternatively, mirror-symmetric lapses force a symmetric r by uniqueness. Requiring equal end areas then gives t=1 because the path has an even number of sites. The observed contact pattern alone imposes no such physical equality.

**Limit.** This is an inverse problem for one supplied spatial discretization. Neither the transverse area of a surveyed sphere nor a physical mass measurement follows. A clock comparison inferred solely from the same unchanged impulses cannot supply the independent lapse profile needed here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_area"
~~~
