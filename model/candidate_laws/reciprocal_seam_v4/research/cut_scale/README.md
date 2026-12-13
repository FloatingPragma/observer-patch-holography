# Can the existing clocks or fields pay for changing contacts?

**No exact payment on the full charged path from the stores tested here.** Even granting an extra coupling to every quantized radiation mode, the old contact has two prices that the new one cannot match. A controller that records the missing work sharply would change what observer 0 reads. This is a test of the [v4 contact work convention](../../SPEC.md#switching-contacts) at one boundary. A conserved reading taken only at complete cycles is a separate hypothesis.

[Replay](store.py) · [All predicted work records](result.json) · [Checks](test_store.py) · [Wiring verification](../../source.py)

## What the three observers compare

Use fresh copies with the lower at 0, 16 or 12, called x, y or z, and colour 1 at the other two. A acts on 16–12, then B on 0–16. At the boundary between these matched release counts, compare the outgoing A price and incoming B price. In edge order A,B the agreed outward electric readings in thirds are (−1,−2), (−1,2) and (3,2) respectively. Hold all exterior ports fixed. In units of six times the release generator the electric costs are a,a,c with a = 5/18 and c = 13/18. Each active exchange adds h(I−S) with h = 3π/2.

Observer 0 and its partners can estimate the means from terminal address counts and full exchange signs on separate banks. For the **stronger** sharp comparison, grant a calibrated joint analyser. A leaves x alone and on y,z reads the two eigendirections of the matrix with diagonal a+h,c+h and off-diagonal −h. B reads the symmetric and antisymmetric x,y combinations and z. This requires a tilted analyser on A including the matching electric records. It is an additional instrument assumption. The comparison predicts the following three prices in increasing order, with d = (c−a)/2 = 2/9 and r² = h²+d².

    A     a, 1/2+h−r, 1/2+h+r
    B     a, c,       a+2h

The replay builds both operators from the [release code](../../dynamics.py). Sharp price readings and uninterrupted address tests use different copies.

## Which stores can pay?

* The two links are bridges. An electric change at fixed charge and exterior has zero divergence. Remove 12, then 16. Each remaining link change is zero. No independent local circulation is left. Electric work from moving the lower is already included.
* On the [parent chart](../../../reciprocal_seam/openwave/row_13/radiation_exchange/PROOF.md), stationary costs are rational and quantized radiation gaps are 2√(k(1−k/36)) with k an eigenvalue of a rational matrix. All are algebraic. A trapped subset obeys the same restriction. Grant the whole set even though the v4 release has no such transverse coupling.
* The [material hand](../../../reciprocal_seam/CLOCKS.md) has a phase gap (5−√5)/2. Its work conversion on release is open. Granting any algebraic conversion still leaves an algebraic gap. Even adding any number of resonant exchange gaps 2h leaves every finite work difference of the form u+vπ with algebraic u,v.

**Exact obstruction.** Suppose additive work holds on each sharp transition with a common switch offset. Two different allowed A prices would then differ by a B price difference plus a difference of store changes. The offset cancels. The right side is of the form u+vπ. Any two A prices differ by a term of this form plus a nonzero integer multiple of r. But r = u+vπ would imply u² = 4/81, v² = 9/4 and uv = 0 by squaring and using the transcendence of π. This is impossible. At most one incoming A price can switch. With zero offset and purely algebraic gaps the only match is a to a. Even a spare isolated detuned two-level contact of gap 2r adds only even multiples of r, so it cannot connect x and both tilted inputs to B. This proof concerns exact equality. It supplies no positive resolution bound on approximate payment with unlimited occupations.

## What changes if a store is supplied?

An arbitrary independent store with finite mean also cannot preserve **every coherent input unchanged** at the boundary while balancing just the mean. Purify the initial store and include all other outputs in its environment. If a physical isometry leaves each pure address input unchanged, the joint output factors into that address and an environment vector. Preserving superpositions forces those vectors to coincide. The environment would then pay the same mean on every input, whereas B minus A reads +h on x, 0 on y and −h on z. This argument allows an arbitrary common offset. It assumes independent preparation and additive end prices.

As a positive control, grant one new store initialized at a sharp reference price. Preserve only the transition probabilities of an immediate A reading followed by B. For each A eigenvector i, send it into the sum over B labels j with amplitude ⟨j_B|i_A⟩, recording Aᵢ−Bⱼ in the store. Add a common initial price of 2h to keep all prices nonnegative. Only x to z has zero amplitude. The eight supported differences are distinct by the same coefficient argument, and one is zero. Thus eight store levels are necessary and sufficient for this **one initialized sharp protocol** with the prescribed probabilities. The tests check the isometry and conservation on all initialized columns. No repeatable controller or reset is supplied.

For x, the two store records differ by 2h. Tracing them out gives observer 0 a probability **1/2** of immediately recovering its lower, against **1** for an unmarked switch. No direct B price measurement is made in this control. Absolute probability uncertainty below 1/4 per prediction would distinguish them. These are computed predictions. A direct address measurement would end that copy.

A smaller change to test first is to hold the contact set fixed across the interval and require a local implementation of its conserved generator. The [simultaneous comparison](../../dynamics.py) already has this algebraic property, but overlapping contacts violate the current matching rule. The present calculation gives no implementation and assigns no energy to a change of schedule by definition.

## Replay

Use the research repository root. The [receipt](result.json) pins the Level 1 release, seed, manifest and archive digests. The archive supplies wiring and priorities only. Omit `--mounted` to check the deposited archive alone.

    m=model.candidate_laws.reciprocal_seam_v4.research.cut_scale
    .venv/bin/python -B -W error -m "$m.store" --mounted
    .venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$m.test_store"
