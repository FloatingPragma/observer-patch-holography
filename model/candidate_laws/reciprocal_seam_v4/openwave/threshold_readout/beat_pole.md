# Does a charge beat give a resonance in the effective interaction?

**The flux response has a resonance at each of the two independently measured beats. The inverse field equation has a zero direction there.** The two interaction ratios stay finite. Thus observing either beat in a charge detector does not by itself locate a singularity of the interaction.

[Four flux readings and results](beat_pole.json) · [Calculation](beat_pole.py) · [Controls](test_beat_pole.py) · [Earlier inverse comparison](inverse_field.md)

## Identify the frequency before testing the flux

Use the [internal beat experiment](../row_15/nine_internal.md) on the same ten holders from 1557806147 to 1557806862, Level 202 radius 7,904. Release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac, supplies the path. This is a simulated follow-up. Keep both exterior readings zero, faces parked, the last exchange held and all electric waits. Four continuing counts make one sweep. The N and P preparations have charge zero and +1 respectively on the first nine. Within each sector use the supplied two lines of least stationary duration cost.

Holder 1557806464’s positive frequencies at launch and one sweep later fix the beat Δ in radians per sweep. Use equal superpositions of these lines with the existing relative phases 1, −1, i, −i. On new copies, measure the flux in thirds at the indicated appointment. From the four means a,b,c,d form [(a−b)²+(c−d)²]/4. This equals the squared modulus of the flux matrix element between the two lines and tests whether that local comparison can see the beat at all. An unread record distinguishing the two lines would give zero.

| Launch | Beat Δ | Pair and continuing count | Squared matrix element | Q₀ at the beat | Q₂ at the beat |
|---|---:|---|---:|---:|---:|
| N | −.227230 | 1557804672 and 1557804864 at 5 | .083161 | .609021 | .410063 |
| P | +.902537 | 1557806144 and 1557804672 at 2 | .102401 | .970816 | .122028 |

The pairs were selected after inspecting their predicted contrasts. Even at absolute error 10⁻⁵ on each flux mean the element's modulus changes by at most √2 × 10⁻⁵. The last two columns are **source predictions in a limit**. No infinite-duration experiment is assumed.

## Separate propagation from the inverse equation

Use all eight [cut appointments](nine_scale.md#forecast-a-separate-experiment). Relative to the first line, write λₘ = exp(−iΔₘ) for each sweep multiplier. Let cₘ be the column of matrix elements of the eight fluxes from line m to line zero, each at its own appointment. For k ≥ 1 the response to a weak positive phase impulse, read k sweeps later, is

    Rₖ = −2 Im Σₘ λₘᵏ cₘ cₘ†.

This is the [ordered response](cut_action.md#from-the-local-rule-to-an-action) before averaging reciprocal entries. If an appointment precedes a source in native counts, finite range makes that entry zero. The calculation checks all the [earlier slopes](nine_scale.json) through staggered delay index 9. For G(x) = Σₖ≥₁ Rₖ x^(k−1), |x| < 1, each mode contributes

    i λₘ cₘ cₘ† / (1−xλₘ) − i conjugate(λₘ cₘ cₘ†) / (1−x conjugate(λₘ)).

With z² = x and hᵢ = 1 on even cuts and 0 on odd cuts, the [staggered response](inverse_field.md#invert-before-comparing-strength) has entries z^(hᵢ−hⱼ) Gᵢⱼ. This follows from delay index 2k−2+hᵢ−hⱼ. The only negative index at k = 1 has zero response. The row and column factors cancel in both ratios Qₐ = Vₐ,ₐ₊₂ Vₐ₊₁,ₐ₊₃ / (Vₐ,ₐ₊₃ Vₐ₊₁,ₐ₊₂), with V = G⁻¹.

Take x₀ = exp(iΔ), w the visible column just tested. Require this pole to be isolated from all other terms, including conjugates. Write G = H + i ww†/(x₀−x). Form the bordered matrix

    M(x) = [ H(x)    w        ]
           [ w†      i(x₀−x)  ].

If M(x₀) is invertible, the upper left block of its inverse is the regular continuation of V by block elimination. At x₀ that block annihilates w by multiplication of the last column. This proves the zero and finiteness of the inverse, conditional on the two checks. Ratios also need nonzero denominator factors. The [control](test_beat_pole.py) diag(1/q,q), q = 1−2x cos Δ+x², has a visible pole together with a zero in another channel. Its inverse diverges. The additional checks matter.

On the registered source at x = (1−10⁻⁶)x₀ the operator norms of G are approximately 176,969 and 167,318 on N and P. Those of V are 2.841 and 17.823. The large numbers illustrate the limit at the **calculated** line centres. Locating those peaks to that accuracy would require finer phase calibration than the following check.

## What the angular uncertainty permits

The [independent readout](../row_15/nine_internal.md#calibration-and-a-common-change-of-clock) allows .00022 radians of angular error. The nominal beat and computed line agree to 10⁻⁸. Test the disk |x−x₀| ≤ r = .00023. Every remaining pole has distance d > .001. Each remaining scalar coefficient changes by at most r/[d(d−r)]. Put the corresponding columns (including conjugates) into Z with a last row of zeros. Append the last unit vector for the scalar corner of M, with allowance r. Collect allowances in the diagonal T. With A = M(x₀)⁻¹ and entrywise absolute values,

    D = |A Z| T |Z†|,
    |M(x)⁻¹−A| ≤ (I−D)⁻¹ |A Z| T |Z† A|.

Indeed the inverse series converges when there is a positive vector b with Db < b. The computation checks this with b = (I−D)⁻¹1, bounding each term entrywise. Both factors of each ratio denominator stay above .075 in modulus on both disks. These numerical checks vary the comparison angle on the specified source. They assume the computed mode table and fixed clocks. The beat readings alone cannot bound errors in the rest of that table. The receipt gives flux means in billionths, other values in millionths except for the unscaled response norm.

**Scope for OW23.** An internal beat at fixed total charge supplies neither the lightest charged excitation nor its spatial scale. A core-radius interpretation would require an independent conversion from that identified excitation to a probe length and a predicted change of interaction there. Neither a sharp pole nor a literal core is necessary for smooth running. This check separates the two predicted resonances from the [variation with delay weights](inverse_field.md) on these prepared guides.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.beat_pole"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_beat_pole"
~~~
