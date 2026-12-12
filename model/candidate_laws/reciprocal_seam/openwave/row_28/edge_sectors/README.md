# Two counters for the proposed cell area

[Triplets across a booked gateway](../reference_entropy/crossing/README.md#how-many-distinct-crossings-would-the-area-rule-require) would require between 0.61667 and 0.62156 distinct crossings per counted cell if they alone supplied the area at the measured colour frequency.

[An opening before movement](../reference_entropy/README.md) admits independent entropy bounds from signed comparisons with the held partner. The location of the physical cut matters even when every sharp probability is fixed.

**Two frequencies determine the representation contribution to the
cell entropy on the paper's heat-kernel branch.** Neither the adopted
pixel nor a clock enters that inverse. The counters have a direct test
on 49 booked Level 202 comparisons. In 20, both centre characters change.
The result measures a change of sector under a specified stock
interpretation. It does not establish the absolute sector of the whole
cut or its proper area.

[Counts and numerical bounds](record.json) · [Replay](measure.py) ·
[Independent checks](test_sectors.py) · [Earlier charge records](../charge_routes/README.md)

## What the two ends can tell

Take the [sharp electric copy](../../../coupled/electric_run.cpp#L109-L172)
on release `20261203-electric-seams-v1`, shot zero. Use the existing
378-owner panel. Each of 60 internal bookings exchanges two stocks and
then undoes the exchange. Restrict to **all 49** with an original single
at each end. Keep a cut around one end. Read x, the outgoing electric
change there at the exchange relative to the return. The opposite end
records −x. The two readings are a single comparison.

| x in charge thirds, smaller address first | −4 | −1 | 0 | 1 | 3 | 4 |
|---|---:|---:|---:|---:|---:|---:|
| Bookings | 3 | 7 | 26 | 4 | 3 | 6 |

Use the declared colour triplet and weak doublet of a single. The colour
levels all read +1. The weak levels read 0 and −3. Thus x modulo three
tells whether the incoming and outgoing stocks belong to different
blocks. In particular x = 3 changes the electric reading while keeping
the weak block. Let z₂ and z₃ denote the actions of the order-two and
order-three centres on a representation. They are scalars in each
irreducible sector. A weak stock has (−1,1), a colour stock (1,ω)
for a primitive cube root ω. Conjugating the convention leaves both
nontriviality tests unchanged.

An unchanged reference at the home multiplies both readings by the same
characters. Its factors cancel in the ratio. Provided no other centre
charge crosses this cut, the relative characters are

    z₂(after)/z₂(before) = (−1)^[x mod 3 ≠ 0],
    z₃(after)/z₃(before) = ω^x.

Here “after” means just after exchange, before undo. An Abelian flux
write carries no additional non-Abelian index on this interpretation.
In a fixed reference sector the result is independent of its unknown
characters. More generally the ratio of the two centre actions pulled
back along the swap acts as identity on the unchanged factor. The
second swap cancels both ratios. Thus **both counters return 20/49**.
Integer changes are exact in this cohort. Errors below a quarter of
a charge third on each leg preserve each rounded difference.

**A test with no choice of reference charges.** Choose uniformly among
the 49 bookings and between its two readings, during exchange and after
return. If a centre character changes, at least one of those two readings
must be nontrivial. This holds separately for each centre, even allowing
an arbitrary fixed spectator sector on every cut or a mixture over them.
Thus **each absolute frequency in this pooled experiment is at least
10/49 = 0.20408…**. The corresponding log dimension floor is
(10/49) log 6 = 0.36566… nats. That floor alone is compatible with
the proposed 0.407742 nats. The colour counter distinguishes the full
gauge-width prediction of at most 0.011694 below. Even two definite
changes among 49 give a pooled frequency at least 1/49. This tests
the assignment of the predicted marginals to the pooled instrument.
A theory assigning them only to an undisturbed reference is outside
this test.

If the baseline contains the stock and its conjugate reference only,
their total centre character is trivial. The relative readings then give
absolute characters during the exchange. At a changed site the sector
is a weak doublet times a colour triplet or conjugate triplet, of
dimension six. The unchanged sites can still carry centre-neutral
representations of non-unit dimension. The mean log dimension is at
least (20/49) log 6 = 0.73133 nats on this proposed cut. Conversely,
with a neutral spectator the same x can start in a nontrivial sector.
The [held-reference audit](../../experiments/held_reference_class/README.md)
explains why the native charge comparison cannot pick the opening.
No simultaneous held-reference and flux measurement was archived.

**Independent check.** Observer 0 (1597151118) and 1597151106 each decode
the same 271 charges from the [commissioned exchanges](../charge_routes/readings.json)
on separate replays. The two recovered words independently predict
every booked x above. Using the original stock alone as the edge index
at each of the 378 homes gives 118 weak, 153 colour and 107 trivial
sectors. This assigns (118 log 2 + 153 log 3)/378 = **0.661056 nats**
per owner. It is a distinct proposal for the cut, with a different
denominator. Neither statistic counts permutations of addresses.

## Inverting the two readings

Use the [finite representation sums](../../../../../../extra/fine_structure_constant_derivation.tex#L430-L490)
with n = 0,…,120 for SU(2) and p,q = 0,…,90 for SU(3). The two
indicators are n odd and p−q nonzero modulo three. For each group let
d and C be the dimension and quadratic Casimir. The proposed law has

    Prₜ(R) = d exp(−t C) / Σ d exp(−t C),
    r(t) = Eₜ[indicator],    ℓ(t) = Eₜ[log d].

For t₂ in [1.1,8] and t₃ in [1.2,8], each r is strictly decreasing.
Indeed dEₜ[C]/dt = −Varₜ(C). The replay bounds Eₜ[C] at the two
lower endpoints strictly below the first nonzero Casimirs 3/4 and 4/3.
Both the indicator and log d are nonnegative, vanish at the trivial
representation and have positive expectation. For either statistic X,

    −dEₜ[X]/dt = Eₜ[X(C−Eₜ[C])] > 0.

Hence one rate per group determines a unique t on these intervals
whenever it lies in range. No independence between the groups is needed.
An unmarked rate of zero lies outside. Bracket both roots on a grid of
10⁻⁸, then compute 4(ℓ₂+ℓ₃). This is a **conditional readout**.
A heat law that fails a further sector check cannot calibrate an area.

| Proposed absolute sector | Weak rate | Colour rate | Four times the inferred mean | With ±0.001 on each rate |
|---|---:|---:|---:|---:|
| Original stock at each home | 118/378 | 153/378 | 3.205348–3.205351 | 3.192876–3.217872 |
| Stock and conjugate reference during a swap | 20/49 | 20/49 | 3.989398–3.989401 | 3.969166–4.009853 |
| Separate gauge-width prediction | 0.38660 | 0.01169 | 1.63096824 | — |

The last row uses the [certified gauge-width map](../../../../../../code/P_derivation/runtime/p_interval_contraction_certificate_2026-07-14.json#L215-L304)
only after the inversions. It returns the predicted two rates using
tᵢ = 4π² αᵢ at the declared weak threshold. The counts and the comparison
were known when designing the test. Rates above are exact **empirical
averages for these two finite menus**. The error column is a sensitivity
calculation, with no population confidence claim or extrapolation to
the unmeasured sphere.

**A further check can fail.** On the stock-only inversion the heat law
requires at least 4.5393% weak spin one or higher. One stock cannot
supply it. On the conjugate-reference inversion at least 2.7279% must
have spin 3/2 or higher. Even two doublets permit spin at most one.
These are support discrepancies for the proposed sector alphabets.
A larger shared cut may carry further representations. The comparison
does not disprove a heat law on such a cut.

The [finite entropy theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L25-L103)
uses Σ p log d for maximally mixed edge factors. The Shannon term belongs
to the bulk. The [proper-area conversion](https://github.com/FloatingPragma/observer-patch-holography/blob/887758b1f6446f92f2299e6b586d7b4c17691cf9/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4921-L4936)
requires a measured shared cut and independent coupling on the same
observer domain. A physical identification needs those edge factors,
a justified reference, the actual representation distribution and the
area correspondence. The calibrated surface identity for OW-28 also
remains open.

## Replay

From the RER root with the research environment run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/edge_sectors
m=model.candidate_laws.reciprocal_seam.openwave.row_28.edge_sectors
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m pytest -p no:cacheprovider -q "$d"
~~~

The mounted check additionally runs the original bounded panel acquisition
on both cuts. It verifies both manifest hashes, the selected port, charge
and booking rows and kernel digests. It does not rehash the entire drive.

~~~sh
python3 -B -m "$m.measure" --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations" | diff - "$d/record.json"
~~~

The interval replay encloses each omitted finite sum beyond C = 80
by 10⁻²². There are fewer than 10⁴ terms per group and each contributes
less than 10¹² exp(−88). Independent tests sum the complete cutoffs,
recover an unrelated synthetic pair of heat parameters and reject a
corrupted booked comparison.
