# What the eight reports establish in the finite first law

**The joint Shannon entropy is stationary at the uniform reference. Its two
entropy slopes are opposite, with the common scale fixed by exchange.**
Use the [class and exterior record](exterior_bins.md) at entry 1235,
including the shared five signs, the two terminal letters and every
trial. The [independent recorder](blind_bins.md) gives the same split
on its own eight labels. The exact response applies to steady differences matched on 1256
at both unprobed appointments. Let q be the change per unit variation in
the independently measured [conserved exchange](../row_23/fold_action.md).

## 2a · From frequencies to the finite first law

Number the eight labels consecutively in classes of sizes d=(4,2,1,1).
The reference probabilities are 1/8 per label and d/8 per class.
[SharedCeiling.lean](SharedCeiling.lean) proves the following implications.

* `ceiling` and `saturation` give H(C,E) ≤ ln 8 with equality at the
  measured reference. The bound includes zero probabilities.
* `split` gives −ln(1/8) = 2π Bᵢ + Zᵢ for each label of class i, with
  Bᵢ = −ln(dᵢ/8)/(2π) and Zᵢ = ln dᵢ. Class surprise and extension
  count are obtained separately. This is precisely the split hypothesis
  of [thermoFirstLawData_passes](../../../../../Lean/Thermodynamics/EinsteinPremiseLink.lean#L96-L123)
  with Ω = Fin 8, τ constant 1/8, and both functions pulled back by
  `label`. Thus the [finite first-law premises](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L108-L134)
  hold on the mass-zero variations of this finite record.
* `balance` differentiates the actual eight probabilities and their four
  class sums. It takes the [checked ticket identity](exterior_bins.py)
  32 δ⟨(0,1,2,2)⟩ = 9q as input. With g = 9 ln 2 / 32 it gives
  δH(C) = gq, δH(C,E) = 0 and δH(E|C) = δ⟨Z⟩ = −gq. The last equality
  concerns derivatives. Conditional distributions can cease to be
  uniform at finite displacement.

The Lean file checks the scalar and differential statements independently.
The first-law link above specifies the substitution in the library theorem.
No tensor decomposition of the six holders is inferred. The [source profiles](bin_profile.md) can be distinguished even when their first-order class entropies agree. The [complete grouping test](eight_regions.md) checks whether another conditioning could locate the change.

## 2b · What a physical boundary must pass

Suppose an independent survey identifies two admitted fixed-proper-volume
variations u and v of this same region with area slopes aᵤ ≠ 0 and aᵥ.
For a common positive η calibrated by ηaᵤ = −gqᵤ, `held_test` gives

    gqᵥ + ηaᵥ = 0    iff    aᵤ qᵥ = qᵤ aᵥ.

This is the [ordinary calibration test](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L90-L115)
on these slopes. A redistribution with qᵥ = 0 must have zero area slope.
The two equal-Q [F and R changes](crossing_bit.md) require equal area
slopes if both qualify. The record ceiling bounds H(C,E). To apply
[saturated_ceiling_on_fixed_volume_path](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L36-L51)
to physical area one still needs a saturated bound for H(C) + ηA along
the admitted two-sided proper-volume paths. The [small-ball step](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RegisterSurface.lean#L220-L241)
also requires independent kernel and area identifications. None follows
from numbering the extension labels.

From `Lean/` run

~~~sh
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SharedCeiling.lean
~~~
