# Does the wave current give the local score?

**The total agrees exactly. The local densities differ by a measurable boundary term.** It vanishes at every site on the stationary [six-holder marker preparations](six_radii.md), so all three regional comparisons survive there. On a moving control, observer 288 can read wave density −1/5 while the local score is +1/5.

[Operator and detector checks](test_pair_flux.py) · [Contact reconstruction](pair_ruler.md) · [Local score balance](stress_balance.md) · [Marker work](work_echo.md)

## 1 · The conserved current

Use one marker of colour 2 among 1s with common electric phase removed. Number the holders along an open path. A and B are the real permutations swapping alternate pairs, fixing waiting ends. At count t call the upcoming permutation A and the other B. For X=A or B set

    U_X=(1−i)(I+iX)/2,    uₜ₊₁=U_A uₜ,    F=U_B U_A.

Put zₜ=exp(−iπt/4)uₜ. Because the forward and inverse steps give (A−iI)/√2 and (B+iI)/√2 on z, both z and w below satisfy the same wave equation,

    zₜ₊₁+zₜ₋₁=(A+B)zₜ/√2,       wₜ=exp(iπ/4)zₜ₊₁−exp(−iπ/4)zₜ₋₁.

At site i define the density on the time interval from t to t+1 and the rightward current through the link i to i+1 at t,

    ρᵢ(t) = −√2 Re[conj(zᵢ,ₜ)wᵢ,ₜ₊₁ − conj(zᵢ,ₜ₊₁)wᵢ,ₜ],
    Jᵢ(t) = Re[conj(zᵢ,ₜ)wᵢ₊₁,ₜ − conj(zᵢ₊₁,ₜ)wᵢ,ₜ].

Subtracting successive densities and using the two wave equations gives ρᵢ(t)−ρᵢ(t−1)=Jᵢ₋₁(t)−Jᵢ(t). A fixed end contributes zero through its outer boundary. This discrete Wronskian is evaluated on solutions of the actual alternating turns. Arbitrary independent initial data for the second-order wave equation can violate the one-step rule.

## How to convert the two local readings

Let qᵢ(t) and jᵢ(t) be the [score and rightward energy current](source_transport.md) for the upcoming visit. Write sᵢ(t) for the sum of the marker probabilities at i before and after that visit. With 𝓛=2I−A−B,

    ρ(t) = [q(t)+q(t+1)]/2 + 𝓛s(t)/2,
    Σᵢ ρᵢ(t) = Σᵢ qᵢ(t) = uₜ† [2I−(1−i)F−(1+i)F†] uₜ.

The averaging is across adjacent count origins. To compare a region to scores at its initial origin, put Hᵢ(t)=[jᵢ(t)+sᵢ₊₁(t)−sᵢ(t)]/2 and set H=0 on exterior faces. Then

    ρᵢ(t) = qᵢ(t)+Hᵢ₋₁(t)−Hᵢ(t),
    Jᵢ(t+1) = jᵢ(t)+Hᵢ(t+1)−Hᵢ(t).

The first line follows from the score continuity equation. The second follows from both continuity equations and the zero exterior currents. In particular only the two H readings at a region's boundary survive when summing the difference over consecutive sites.

**Derivation.** Write u=uₜ, v=U_Au, dᵢ=|vᵢ−uᵢ|². This is the odd probability of the active pair, zero for a wait. The [triple formula](source_transport.md) and its next-origin balance give

    qᵢ(t)   = dᵢ+|vᵢ−u_B(i)|²,
    qᵢ(t+1) = dᵢ+|uᵢ−v_B(i)|².

If B fixes i both give 2dᵢ. If A fixes i there is no active contribution. Substitute wₜ and wₜ₊₁ into ρ and remove the common phases. The result is

    ρᵢ = sᵢ − Re[(1−i)conj(uᵢ)(U_B v)ᵢ + (1+i)conj(vᵢ)(U_B† u)ᵢ]
        = sᵢ − 2 Im[conj(uᵢ)vᵢ] − Re[conj(uᵢ)v_B(i) + conj(vᵢ)u_B(i)].

Summing the first line gives the stated total. In the second use −2 Im[conj(uᵢ)vᵢ]−dᵢ=(sᵢ−s_A(i))/2, directly from the two-site turn. Subtracting the mean of the two score formulas leaves (2sᵢ−s_A(i)−s_B(i))/2. These quadratic identities extend by averaging to arbitrary mixtures in the marker sector. Average the products before averaging away phases.

On preparations stationary under each layer separately, squaring each layer gives the corresponding permutation. The two permutations act transitively on the path, so marker probabilities are uniform. Each internal face has zero score current once per sweep, when active. Since the sum of scores on either side returns after the sweep, its other current also vanishes. Thus H=0 and ρ=q on these preparations. This applies to the marker arms and their linear contrasts. It does not extend the wave equation to a background containing other inventories.

## 2a · A sign that the boundary correction matters

Use 288–291–290–481–483–480 on Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior. These are calculated follow-ups. Start with B serving 01,23,45 then A serving 12,34 then B. Each holder counts the waits. Supply the marker on 288 and 291 with amplitudes (3−i,3+i)/√20. After the first count the amplitudes are (1,2)/√5. Test the interval from count one to two.

* On separate copies at both stops compare 288 and 291 in a random common [colour basis](one_visit.md). The match rate is .45 both times, giving q₀=2(1−2×.45)=.2. On other copies the two marker rates are (.2,.8) then (.2,.4). Thus (s₀−s₁)/2=−.4 and the corrected value is −.2.
* For an independent reading add a coherent all-1 reference with equal weight, as in the [delayed measurement](work_echo.md). Use fresh copies at counts 0,1,2,3. Only 288 measures the two colour quadratures. Twice each match probability minus one gives the real or imaginary part of its amplitude. In order the complex answers are (3−i,2,2,3−i)/√20. The temporal formula alone gives −.2.

Absolute error .001 per rate costs at most .006 on the corrected score. For the temporal reading it costs less than .028 since the amplitude error e is at most .002√2 and the product error bound is (2+2√2)(2e+e²). These estimates assume calibrated reference phases and the stated preparations. The tests multiply the density and current operators exactly using dyadic entries on both origins for lengths 2,3,4,5,6,13. The terminal test uses all 729 colour words.

**2b · Limit.** This connects one wave current to observer comparisons. It supplies neither a physical energy unit nor the response to proper strain. In particular a negative local wave density on the control is no evidence for negative gravitational mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_flux"
~~~
