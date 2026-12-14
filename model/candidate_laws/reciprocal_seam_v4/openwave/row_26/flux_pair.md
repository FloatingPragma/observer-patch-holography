# Which field readings predict the first entropy change?

**At release every one-face and adjacent two-face reading agrees between
two preparations. The eight-face entropy slopes differ by .06038 nats.**
One further square reading at face 7 after a free field step recovers the
missing correlation. The test separates a measurable part of the entropy
premise from an assignment of energy to individual faces.

[Observer 124 reads the directed current](crossing_action.md). [Three nested regions](compact_action.md) test whether one compact source can explain all the entropy readings.

[Measurements](flux_pair.json) · [Replay](flux_pair.py) ·
[Independent tests](test_flux_pair.py) · [Reference and cap calibration](cap_mix.md)

## Two local impulses

Use observer 0's enrolled Level 3 chart, release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`.
The wiring is archived. The c5 vacuum, pulses and terminal readers are
prepared comparisons. Use the inherited free field only, with no matter
release or joint interaction. As in the [field calibration](../joint_field/SPHERE.md),
divide electric E and raw face flux Φ by √18. Write C for seam by face
incidence, A for diagonal area and P = Φ − CᵀE/6 for centred flux.

At preparation the holders on 84–87 and 121–126 apply a change

    ΔΦ = x (e₄₀−e₄₁) + y (e₃₃−e₄₉),       ΔE = 0.

These are rows 123 and 171 of C. The local phases exp(i x E₁₂₃)
and exp(i y E₁₇₁) give the shifts by the unit-action bracket. Each
dipole preserves the total flux. Use fresh copies for different stops.
Take x equally likely ±1, then y=x or y=−x. Keep the random labels
out of the receiving register. For the control choose y independently
with the same two signs.

All four areas are one. The kinetic price added on each of the four
faces is ½ on average, with no change to the potential contribution.
The full conserved free quadratic above blank increases by 2 in the
[energy convention](smooth_cap.md) on all three ensembles. No seam
touches one face of each dipole. On the algebra of potential differences
and centred fluxes of any one such face or adjacent pair, the mixture
therefore depends on at most one fair sign. Even the full collection of
these **separate marginals** agrees. Joint records across the two
dipoles, larger neighbourhoods or later readings need not agree.

## An entropy derivative measured by three squares

On a tested cap let R be its reference, W its displaced ensemble.
Mix in W at a small probability t, with the flag unread. The right
entropy derivative at zero is the change of mean K = −log R. For
these face sets the total flux distribution stays fixed. After
conditioning on it the reference oscillators are faithful, with smallest
symplectic eigenvalue above .50002 in the numerical calibration. The
finite mixture has finite relative entropy because its modular cost
is finite. As in the [first-law argument](../joint_field/pair_region.md#why-the-reading-is-an-entropy-derivative),
the entropy increment is t times that cost minus a relative entropy
that is o(t). A single fixed displacement alone preserves entropy.
The derivative is neither the entropy change at t=1 nor in general the
relative entropy of W.

Write a, b, c for the second moments of x, y and their product respectively.
Because K is quadratic, its predicted slope is

    S′ = α a + β b + γ c.

Compute α and β by applying the vacuum quadratic form to the two unit
dipoles and γ by polarization on their sum and difference. No target
entropy is used for calibration. The same coefficients hold for any
classical random choice of these amplitudes with finite second moments.

To recover the moments use W and blank on separate copies. At release
the excess mean squares of P₄₀ and P₃₃ give a and b. One field step
uses Φ′=Φ−CᵀE/3 and E′=E+C A⁻¹Φ′/3. Thus

    ΔP′ = (I−CᵀC A⁻¹/18) ΔΦ,     ΔP′₇ = (x+y)/18.

Face 7 borders each positive end twice and each negative end once.
If f is its delayed excess mean square, c = 162 f − (a+b)/2.
The unshifted field has zero means. For the equal, opposite and
independent signs f is 1/81, 0 and 1/162 respectively. These are
readings on the fully prepared copies. Taking the difference on a
fraction t scales all three excess squares by t.

| Faces | α | β | γ | Same signs | Opposite signs | Held mixture |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 3.362663 | 0 | 0 | 3.362663 | 3.362663 | 3.362663 |
| 8 | 3.557792 | 2.777715 | .030191 | 6.365698 | 6.305316 | 4.261278 |
| 12 | 3.895357 | 2.995948 | .044748 | 6.936053 | 6.846556 | 4.657768 |

Equivalently S′ = (α−γ/2)a + (β−γ/2)b + 162γ f. All three
weights are nonnegative on each of these caps. Thus local kinetic
comparisons **at two stops** suffice on this family. Their weights
depend on the chosen cap. The formula gives no instantaneous source
on a single spatial slice.

For the held check take y=x/2 with probability .8 and y=−x/2 otherwise. The squares give 1, ¼ and 1.85/324.
Dropping the correlation misses by more than .009 on eight and
twelve faces. The five-face control sees only the first dipole.
Independent signs give the midpoint on each cap.

As a separate check use Gaussian displacement noise with covariance
t times the same second moments. It has the same first derivative.
Direct one-sided entropy differences at steps 10⁻⁷ and 2×10⁻⁷ agree
within .00002. With exact chart and pulse calibration, errors of
10⁻⁵ per excess square give at most 163×10⁻⁵ on c and below .00015
on each slope. These are conditional tolerances, without a finite
sample claim.

## Does the same source stay inside the eight faces?

**No, on two specified ways of assigning the energy.** Set n=0 at the
impulse, before any free step. Stop other copies after n complete free
steps, without intervening readout, relay or extra probe. These are
counted exposures, without a proper-time calibration. At each stop
compare against the freely evolved vacuum and take the same right
derivative in the admixture probability t. The following entries are
pairs in the order same signs, opposite signs.

| n | Direct energy | Positive energy | Full entropy slope |
|---:|---:|---:|---:|
| 0 | 2, 2 | 2, 2 | 6.36570, 6.30532 |
| 1 | 1.77778, 1.77778 | 1.81710, 1.81711 | 6.30138, 6.22783 |
| 2 | 1.64013, 1.63770 | 1.69672, 1.69289 | 6.22687, 6.12261 |
| 3 | 1.84011, 1.81833 | 1.84730, 1.82598 | 6.06787, 5.94596 |
| 4 | 1.74329, 1.71530 | 1.75741, 1.73281 | 5.67012, 5.52198 |

For the direct assignment give each face i the mean of

    Φᵢ(Φᵢ−(CᵀE)ᵢ/3)/(2Aᵢ) + Σₑ |Cₑᵢ| Eₑ²/4,

with symmetric products. This sums to the conserved free quadratic but
need not be positive locally. After one step the external faces still
have zero raw flux shift. Thus their entire excess is the external
half of each crossing electric square. Two crossing seams have shift
±x/3 and six have shift ±y/3, with no overlap. The eight-face loss
is **(2a+6b)/36**. It is positive for every nontrivial amplitude
distribution here, including 7/72 on the held mixture.

The positive assignment uses the [corrected potential](smooth_cap.md)
and centred kinetic price. It too sums to 2 across the whole chart
on each sign, yet the eight-face share is below 1.85 at every later
stop listed. A tolerance of .001 on each regional excess is sufficient
to resolve both departures from the opening value. The entropy slope
now includes the changed central total-flux term, stored separately.
Each displaced component still has the vacuum covariance, so the same
first-law calculation applies including the Gaussian centre. The test
propagates the raw shears independently of the modal rotations.
These data exclude a stationary eight-face source from this start
under these assignments. They leave other local allocations, later
time averages and a release with additional interactions open.

No fixed rule using only the separate one-contact marginals can
supply this entropy derivative on both inputs. This includes any
common weighting of the initial kinetic prices. The extra reading
recovers a correlation on the stated preparation class. It does not
select a stationary source, a physical stress tensor or a proper
region. The [area and fixed-volume comparison](finite_surplus.md)
and an implication to probe motion still require those identifications.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.flux_pair"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_flux_pair"
~~~
