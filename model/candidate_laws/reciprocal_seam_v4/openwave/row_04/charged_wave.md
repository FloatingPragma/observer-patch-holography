# Does the charged matter wave keep moving?

**At every matched stopping count the ten holders can still detect a spatial difference and distinguish the wave from a frozen release.** This holds for every pure two-position launch ray, both tested fields and the entire band |k| ≤ .4. It uses the same finite guide as the [matter-wave test](../row_30/README.md), including both ends, for arbitrarily many registered visits. There is no assumption of indefinite plane-wave propagation through a wall.

[Predicted reports](charged_wave.json) · [Replay](charged_wave.py) · [Independent boundary and interval tests](test_charged_wave.py) · [Original scope of 04](SCOPE.md)

## Three comparisons on fresh copies

Use the [five pairs of holders](../row_30/README.md#the-comparison) from 1207 to 1237 on Level 4, seed 2026120113. Release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6` supplies the wiring. These are simulated follow-ups. At each count the enrolled holders use their continuing records from release, including waits. Keep the same exterior, three held positives, parked faces, field background f = −1 or 0 and one lower among nine vacancies. Supply the same normalized internal ray in each cell and the adjacent amplitude ratio −exp(ik). Every placement carries its own link writes.

* **Charge and purity.** The sharp electric cuts locate exactly one lower, with all positions counted. On separate copies compare matching placements with their electric writes, testing the odd exchange of two equal-age releases. Its probability is zero. Equivalently reconstruct the placement table R from sharp and paired sum and quarter-turn projections, then use (1−tr R²)/2. Align placements using consecutive whole exchanges. An unread record of the original cell gives .4 on this test at every count, since the five cell alternatives remain orthogonal. Their sharp charge sum alone would still pass. A full mark of the initial position gives S = .9 at release since the two end probabilities sum to .2.
* **Spatial difference.** On separate copies of one age ask for the odd sign on each of the nine neighbouring links. Include the electric write when the lower moves across the link. Add the nine unconditional probabilities to give S. We obtain **S > .331 at every count**. A coherent uniform amplitude over the ten positions gives zero. Incoherent inputs can give a large S, which is why the purity test matters.
* **Change.** Compare two copies two counts apart. The odd exchange probability (1−tr RₙRₙ₊₂)/2 exceeds .000244 on f = −1 and .00219 on f = 0 at every n. On the three actual rays Z, X, Y at all nine signed pitches on each field the probability exceeds **.086**. A frozen input gives zero. This detects a change in the complete recorded pattern. A stationary density with changing coherences can also give such a signal.

The [neutral calibration](../row_30/neutral_clock.md) extends the lower comparison to extra uppers in the uniform neutral order sector. For arbitrary initial correlations use [two early checks](../row_30/paired_check.md). An error ε in total variation for an arbitrary aligned one-copy effect costs at most 9ε on S and 2ε on either exchange frequency for independent copies. At ε = .000045 the weakest lag lower bound still exceeds .00015 before terminal instrument errors. These are resolution requirements on simulated probabilities. The signs on occupied links concern the lower placements only. Other neutral exchanges are ignored.

## Why a first sweep suffices

Write A for the within-cell matching and B for the other matching. After removing the same electric mean from each count, put

    g = π/4,   d = (6f+9)/216,   w = √(g²+d²),
    b = cos w + i d sin(w)/w,   t = i g sin(w)/w,
    A₀ = [[b,t],[t,b*]],  B₀(k) = [[b,−t exp(−ik)],[−t exp(ik),b*]],
    H = diag(exp(i(g+d)), exp(i(g−d))).

The first matching has block exp(−ig) A₀ on each cell. The second has the reversed block on each inner link. Its two unpaired positions experience only their electric phases, represented by exp(−ig) H. Compressing the sweep onto the launch carrier gives

    −i M(k) = −i [4 B₀(k) + H] A₀ / 5.

There are four internal interfaces and one pair of ends. This is an exact return amplitude after one sweep. It is not iterated as a closed two-dimensional motion. For any initial ray v the complete placements at ages n and n+2 have overlap C = −i v†M(k)v since the same unitary prefix follows both initial copies. The next two counts act as BA at even n and AB at odd n. Removing a scalar phase here fixes an algebraic convention. All three reported comparisons are phase independent.

### Spatial bound

The interior matrix B₀(k)A₀ has determinant one with eigenvalues exp(±iω). The [contact formula](../row_30/README.md#from-the-ordered-visits-to-the-band-bound) gives cos ω > .956 and |sin ω| < .29 throughout. The boundary matrix HA₀ is unitary. Thus

    Re C + Im C ≤ .8(.29−.956) + .2√2.

On the current placement ray ψ let P and Q sum the odd projections on the two respective matchings in the order about to act. Within each matching these are disjoint, so each sum is a projector. In particular S = ⟨P+Q⟩. Remove the electric differences for just this calculation. The two gates become I−(1+i)P and I−(1+i)Q. The corresponding overlap is

    C₀ = 1 − (1+i)S + 2i ⟨Qψ,Pψ⟩.

The last inner product has modulus at most S/2. Restoring the diagonal electric term changes each unit-time gate by operator norm at most d, by integrating the generator difference between unitaries. Therefore |C−C₀| ≤ 2d, with 2d ≤ 1/12. Combining the bounds gives

    (2+√2) S ≥ 1 − Re C − Im C − 2√2 d
              ≥ 1 + .8(.956−.29) − .2√2 − √2/12.

This proves the stated spatial bound for either parity without measuring an absolute phase. It extends by averaging to mixtures of these launches. The equal-age purity statement is for the pure launches.

### Change for every internal ray

Here is an interval certificate for the weaker worst-case lag. It checks that the numerical radius of M is below r = .999755 for f = −1 and .9978 for f = 0. It needs no angular sampling.

Let Δ = det M, F = tr(M†M) and tr M = X−h+ic, with X+ic = tr M(0). Direct multiplication gives h = 1.6 |t|²(1−cos k) between 0 and .065. Both Δ and F are independent of k. For each angle φ the Hermitian matrix Z = rI−Re(exp(−iφ)M) has positive trace since |tr M| < 2r. Its determinant is

    r² − r Re(exp(−iφ) tr M) + (|tr M|² − F + 2 Re(exp(−2iφ) Δ))/4.

Set a = tan(φ/2), q = r²+(X²+c²−F)/4 and multiply by (1+a²)². Dropping nonnegative terms using r > X/2 and h ≤ .065 bounds the result below by the polynomial with ascending coefficients

    p₀ = q−rX+Re Δ/2,            p₁ = −2rc+2 Im Δ,
    p₂ = 2q−3 Re Δ−.065X,        p₃ = −2rc−2 Im Δ,
    p₄ = q+rX+Re Δ/2−.065(r+X/2).

The [interval check](test_charged_wave.py) gives p₀ > 10⁻⁶, p₄ > 3.45 and p₂−p₁²/(4p₀)−p₃²/(4p₄) > .05. Complete the squares in the constant and quartic terms. This also covers φ = π by the leading coefficient. Hence Z is positive definite in every direction and |C| < r. The odd probability exceeds (1−r²)/2 at all ages.

## Limits

This joins the finite persistence and dispersion tests on one charged preparation. The measured angular frequency remains a branch difference. Neither the lag nor the local signs identify a rest energy, net drift, permanent spatial confinement, a particle species or a three-body binding threshold. The guide, carrier, phase-sensitive detector and exchange rule are supplied. This supplemental result leaves the [scoped forecast](SCOPE.md#what-this-can-support) and frozen packet unchanged.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -m "$p.charged_wave" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charged_wave"
~~~
