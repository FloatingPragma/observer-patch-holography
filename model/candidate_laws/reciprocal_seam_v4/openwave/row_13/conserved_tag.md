# Can the holders distinguish the low packet from a gap at any later count?

**One sweep suffices on the prepared six-mode family.** A phase comparison gives a return modulus above .9388 at every completed count, for as long as the four visits repeat intact. A preparation with a neutral division and zero charge on both inner seats gives less than .929. This holds even if both seats carry uppers, with arbitrary colour correlations. Pinning two actual vacancies in the interior gives a stronger bound below .503, with no neutrality condition.

[Records](conserved_tag.json) · [Calculation](conserved_tag.py) · [Checks](test_conserved_tag.py) · [Preparation and visit costs](protected_split.md)

## One extra comparison

Use the [distributed preparation](protected_split.md#how-the-input-is-made) on 1557806156 through 1557806862, Level 202 radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Each holder counts continuing records from preparation, including waits. Keep zero exterior, all link writes and parked faces. Use the same calendar on every copy. These are simulated follow-ups. The 36 calibrated probes refer to the six private columns **after** encoding. The earlier preparation success .688 on the filter route is separate.

Starting at count t, compare the next four counts Uₜ coherently with a matched bypass on the entire guide. Supply common route phases, no residual arm mark and both outputs. As in the [bypass comparison](../row_15/phase_price.md#what-the-holders-can-compare), the plus probability per release at phase α is

    p = (1 + Re[exp(iα) ⟨Uₜ⟩])/2.

The phase 1.8 radians was chosen after exploring the packet. At this setting p > .9694 for every coherent combination or mixture of its six columns. Without the four-delay filter p < .901. Taking just the symmetric neutral projection of the original signed launches gives p < .590. The [integer checks](test_conserved_tag.py) use the 36 rates for each preparation and allow 10⁻⁶ per frequency including preparation, propagation and rounding. As in the [six-column calibration](protected_split.py), each diagonal error costs one unit and each off-diagonal component two. Six rows give operator error below 16 units by the maximum absolute row sum. This is a required precision on the predictions.

Write Wₜ for evolution from the initial comparison through count t and U for the initial sweep. Periodicity gives Uₜ Wₜ = Wₜ U. Hence the **complex return** is unchanged even between sweep boundaries, using the next four actual visits in order. This needs no waiting-time limit. If the common bypass phase is unknown, use two quadratures at one origin. The modulus is insensitive to that offset. Marking which arm moved destroys the test.

In the specified phase convention, more than **.8776** of every prepared input lies in the invariant frequency window 1.8 ± π/3 radians per sweep modulo 2π. Indeed a line with multiplier exp(−ix) contributes cos(x−1.8), at most 1/2 outside and at most 1 inside. The measured mean exceeds .9388. The window is transported by Wₜ. Its location depends on the reference. Whole turns, the duration cost, an absolute mass and a conserved binding threshold are unresolved.

## Which gap preparations are excluded?

Every path edge acts once in a sweep starting at **any** count. Each edge's electric reading changes only at that visit. Its other electric phases commute through the other gates and may be grouped with its own gate. A return to a specified value of a cut forbids charge transfer there. A return to fixed vacancy positions forbids transfer of vacancy across **every** cut by the same prefix-count argument.

For a zero-charge label facing any occupied nonzero charge, the squared cut change Δ in the two alternatives obeys |Δ| ≤ 27. Both cut values lie in [−6,6] and differ by at most three. The same bound holds for upper facing vacancy. By the [registered comparison](../../SPEC.md#the-local-comparison) the stay probability is

    1 − (g sin w / w)² < .503,    w² = g²+(Δ/216)²,    g = π/4.

The test checks the endpoint by a rational lower bound for sin(w)/w. Thus each required stay has amplitude norm below .71. Coherence of other labels does not change the bound.

* **Two specific vacancies.** Compress the sweep to the same two vacancy positions on input and output. Across each boundary between a vacant and occupied seat the transfer part vanishes in this compression. The other gates have norm at most one. There are at least two such boundaries, except for the first two or last two seats together. Thus the return modulus is below .503, or below .71 in the two end cases.
* **A neutral division with a gap in charge.** Require three colours, one lower and the remaining seats of charge zero on each side of cut j, with seats j,j+1 both of charge zero. Then j is 4,5 or 6 in the numbering 0…11. No vacancy locations, determinant signs or internal phases are specified. The three cuts j−1,j,j+1 are zero before and after a return. They cannot transfer charge on that return.

For the second case write the compressed sweep as B K A. Group the visits on those three cuts into K without changing their order. The outer visits in A and B are unitary on the gap space. This ordering is possible because on either side only the nearest outside visit shares an endpoint with K, and it touches just one of its three gates. All earlier outer visits on that side can follow it into A, and all later ones into B.

Let P require both extra seats j−1,j+2 to have charge zero as well. K preserves this distinction. It has norm at most one on P and below .71 off P, where at least one outer boundary of the gap must stay. For j = 4 or 6, P is empty. For j = 5, P uses all four neutral seats at 4…7. In A B the two remaining outside groups make their visits once each. Returning to P requires a stay on 3–4 and 7–8 since all other sites are charged. Thus ‖P A B P‖ ≤ .503.

On a unit gap input x put a = ‖P A x‖ and b = ‖P B† x‖. Then a²+b² ≤ 1+‖P A B P‖ by stacking the two maps vertically and bounding the two off-diagonal blocks of their product with its adjoint. Consequently

    |⟨x,B K A x⟩| ≤ ab + .71 √[(1−a²)(1−b²)]
                   ≤ .71 + .145(a²+b²) < .929.

These bounds allow arbitrary coherence **within** each stated preparation and classical mixtures of cuts, times or vacancy pairs, followed by the same undisturbed calendar. An arbitrary coherent sum across different gap locations need not satisfy the bound.

## How much overlap is still possible?

At a chosen count let q be the probability of a specified gap projector. Project a purification onto that subspace and normalize. The angle between the two rays is arccos √q. The sweep preserves that angle. The triangle inequality for ray angles gives, for a gap return bound b,

    arccos b ≤ 2 arccos √q + arccos .9388.

Thus q < .885 for a particular interior vacancy pair and q < .99982 for the general middle charge gap. The second bound excludes complete preparation in the gap while allowing considerable overlap. In the packet's symmetric neutral sector a specified vacancy pair already has weight at most 1/6 by neutral order alone. The value of the return test is its conserved distinction from rival preparations **without** that symmetry assumption. A superposition of other kinds of split, actual monitoring in flight, and persistence of a localized body require separate comparisons.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.conserved_tag"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_conserved_tag"
~~~
