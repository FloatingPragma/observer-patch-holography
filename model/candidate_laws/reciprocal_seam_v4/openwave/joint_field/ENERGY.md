# What pays for the first transfer?

[Joint rule](ACTION.md) · [Energy measurements](energy.json) · [Calculation](energy.py) · [Independent checks](test_joint.py) · [Single-generator control](RANGE.md) · [Row 15](../row_15/README.md)

**On an equal random launch the field gains energy while the two holders report exactly the same location frequencies and exchange sign as before.** No change of matching has yet occurred. Thus the natural sum of free field energy and matter exchange price misses a contribution even within the first comparison. This is a test of the proposed extension. It does not imply that registered v4 fails its isolated bridge comparison.

## What to measure

On 10–11 choose the two sharp positions of the lower with equal probability, leaving the upper on the other end. Keep 13 vacant and parked. Use the same translated incident field on each launch. This is an incoherent mixture. A coherent difference is a separate experiment. Use the [Level 1 balanced reference and c5 input](ACTION.md#reduction-using-the-three-addresses). Ask 10 and 11 about arrival on fresh copies, and compare the two signs of the whole exchange including its electric write on others. Compare the field on three separate terminal copies with zero, one or two further free field steps.

The [parent free invariant](../../../reciprocal_seam/SPEC.md#electric-seams) in flux variables is

    Q = EᵀE + Φᵀ A⁻¹ Φ − h sym(Eᵀ C A⁻¹ Φ).

Here sym means the Hermitian average with the adjoint. Use χQ in the same phase convention as the exchange g(I−S). This gives the registered electric coefficient on a bridge. This is one candidate energy. The discrete step admits multiple choices of generator.

Use the same measured mode axes as in the [area experiment](AREA.md). On an axis λ write S₀,S₁,S₂ for the three diagonal second moments of Y, and d = 2−λ. They may be subtracted against the same held background. Then

    Q_λ = Y² + Z² − √λ sym(YZ)
    Δ⟨Q_λ⟩ = [S₀ + (2−d²) S₁ + S₂] / (2λ).

Indeed Z = (Y₁−(1−λ)Y₀)/√λ and Y₂ = d Y₁−Y₀. Elimination of the mixed moment gives this identity. The remaining electric projection onto the kernel of K is fixed by divergence on this connected chart. Project the electric reading onto the span of the oriented endpoint differences, or average the three possible projected squares with the measured address frequencies. The central face flux is zero. This accounts for the static electric part as well as all 26 transverse modes. The control with the pair held gives the same χQ excess 1/24 against the held lower at 10 at all four stops.

## Why the sign of the change is forced

Let P select the lower at 11 and write E = y + J e P, where e selects the active edge and J = 3. In these coordinates S is a two-word flip. With x the incident y reading on that edge the first generator, up to a scalar, is

    [[−d,−g],[−g,d]],    d = (x+3/2)/36,    w² = g²+d².

For each x it acts unitarily on an equal mixture. The reduced two-word density remains I/2. The second factor is common to both words in the translated coordinates. Consequently an address reading or any field-independent two-word measurement, including the dressed exchange sign, is unchanged. This comparison resets neither field nor word during the contact.

Use the Heisenberg projector Pₛ along that first exponential and D = ∫₀¹ Pₛ ds. Just before the magnetic factor the electric and magnetic flux readings are

    E_* = y + J e P₁
    Φ_* = Φ − h Cᵀ(y + J e D).

Substitution of the final magnetic shear into Q changes its cross term to **plus** in these intermediate variables. Subtract initial Q, using free conservation on y alone. In the normalized two-word trace, all linear terms cancel because every Pₛ and D has trace one at every y. This also works next to a flux derivative since that trace is constant. The quadratic term in P₁ from E_*² cancels the initial one. The remaining change in χQ is

    χ J² Kₑₑ × average[ tr(D² − sym(D P₁))/2 ].

At fixed x the normalized trace tr(Pₛ Pₜ)/2 is (1 − (g/w)² sin²(w(s−t)))/2. Integrating over the square and subtracting its t=1 side gives the bracket

    r(w) = (g/w)² sinc(w) [sinc(w) − cos(w)] / 4,   sinc(w) = sin(w)/w.

**A bound requiring only a second moment.** Suppose ⟨x⟩ = 0 and ⟨x²⟩ ≤ 32, as follows for the displaced c5 input here. The probability of w > 1 is at most (32+9/4)/(36²(1−g²)) < 3/40. Below that cutoff sinc(w) ≥ 5/6. Also sinc(w)−cos(w) = ∫₀ʷ t sin(t) dt / w ≥ 5w²/18. So r ≥ 25g²/432 there. Everywhere r ≥ −1/16 by completing the square and g ≤ w. Since g² > 9/16, the average exceeds 1/40. The [scalar check](Records.lean) uses the stated analytic premises.

On 10–11, Kₑₑ = .13409961686. The lower bound on the gain is **.000279374**. Direct Gaussian integration gives **.00048519343**. The three electric snapshots plus the unchanged static contribution give the same gain within 10⁻¹¹. The [independent integration](test_joint.py) uses the full two-word matrix exponential and the integral D. A true bridge has Kₑₑ = 0. On 0–16 the isolated exchange and electric changes cancel.

The same argument mode by mode replaces Kₑₑ by λ times the squared active seam component of its normalized electric axis. All terms are nonnegative after averaging, with a strictly positive sum. Thus even arbitrary **positive fixed weights** on those free quadratic modes, plus any fixed field-independent two-word observable in this translation convention, fail the comparison. Changing the common coefficient, pricing the upper or imposing a different absolute energy zero cannot repair it. The result leaves open field-dependent interaction energy, a driven apparatus exchanging work, other dressings and other dynamics.

## The four-contact comparison

Use the coherent strict opening at 10, then 10–11, 10–13, 10–11, 10–13. For each visit compare g(1−⟨S⟩) on the same active link before and after. The switch column is the separate change from reassigning that term immediately before the visit. All prices are per comparison in the stated phase units.

| Visit | Change of χQ | Change of exchange | Sum during visit | Switch before visit |
|---:|---:|---:|---:|---:|
| 1 | .0067702 | −.0073548 | −.0005846 | 0 |
| 2 | .0112563 | −.0134304 | −.0021741 | −.7780433 |
| 3 | .0141696 | −.0148596 | −.0006899 | .3927884 |
| 4 | .0147719 | −.0143500 | .0004219 | .1744525 |

The [receipt](energy.json) separates both field parts and gives the upper-erasure control. The two occupation cutoffs agree to 10⁻⁸ on the four differences. These are numerical diagnostics. The proof of a nonzero within-contact discrepancy uses the separate equal random launch.

## Consequence for the masses

The two complete [nine-plus-companion preparations](../row_15/README.md) each carry ten occupied addresses and two uppers. Even with all transverse modes included, a rule adding b per occupied address and a per upper to the generator adds the scalar 10b+2a on either complete preparation. Each isolated nine would instead be assigned 9b+a or 9b+2a. All matched-duration field, area and exchange readings above are insensitive to those two constants. The [booked rotation control](../../../reciprocal_seam/openwave/row_02/enclosure/turns/README.md) shows why a compensating drive must be priced independently. The [idle versus release instrument](../../SPEC.md#what-a-complete-cycle-can-still-predict) detects a phase paid solely on release. A portable price incurred for the same duration on both arms cancels.

An independent rest reference could come from recoil at distinct calibrated momenta on the same persistent object if an appropriate dispersion law has been established. The field comparison here supplies neither that identification nor an absolute energy calibration. The two target masses play no role in the calculation.
