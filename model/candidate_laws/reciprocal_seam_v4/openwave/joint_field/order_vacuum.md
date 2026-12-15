# Does changing the order of exchange and the magnetic step change a receiver's answer?

**Moving the observation boundary through the magnetic step preserves every address probability when the preparation moves with it.** Keeping the original vacuum at the new boundary changes even the first arrival. This is a prediction for the [supplied joint operation](ACTION.md). [Registered v4](../../SPEC.md#what-stays-fixed) releases matter on trees with fixed exterior. It does not choose an operation on closed faces.

[One-contact results](order_vacuum.json) · [Calculation](order_vacuum.py) · [Independent checks](test_order_vacuum.py) · [Collider transfer experiment](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v4/families/one_quantum/NOTE.md)

## 2a · Which clock comparisons carry over?

Let Aⱼ be the complete electric and exchange exponential on matching j, paying every electric term once. B is the magnetic shear alone. Every holder counts one continuing record for the two factors together. Keep the same contact sequence, waits and number of records on both runs. With the rightmost operation first,

    Uⱼ = B Aⱼ,       Vⱼ = Aⱼ B = B† Uⱼ B,
    Vₙ…V₁ = B† Uₙ…U₁ B.

Thus changing the preparation ρ to B†ρB and each terminal question P to B†PB preserves all probabilities, for every n. A common shift of the observation boundary explains this equality. It covers different matchings and arbitrary correlations in the preparation. It requires transporting the **whole** preparation, including any displacement, relative phases and field reference.

* An address projector already commutes with B. So does a path exchange that moves the lower with the prescribed electric translation, fixing magnetic flux Φ and adding no field-dependent phase. B is a function of Φ only. A group level reader built as a fixed linear combination of these transfers and address projectors also commutes. Keep the same level vectors. The argument applies to products on disjoint groups.
* A physical field reference can be retained by transforming the field question too. For each mode with shear r=√λ, B takes (Y,Z) to (Y+rZ,Z). Thus the [quadratic energy](ENERGY.md) Y²+Z²−r sym(YZ) becomes Y²+Z²+r sym(YZ). Static terms stay fixed. Likewise transport each number projector, including the cutoff if used. This carries the full distribution and any before/after **mean** difference. Separate copies suffice. No joint measurement of incompatible energy and transfer questions is implied.

For the Collider's reported .146 and .331 receiver middle-home probabilities at count 93, this gives an exact prescription for an equivalent comparison at the other boundary. It applies also to the translated level question under the stated implementation. The result does not independently reproduce the numbers or control finite oscillator truncation. A calculation in a truncated space needs the conjugated subspace and operations or a separate error analysis.

## 2a · What fails at the same fixed preparation?

Use [the sharp Level 1 trial](FIRST.md) on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Observer 10 starts with a lower, 11 an upper. Use the same balancing colours and field means as in that trial. At count one ask 11 whether it holds the lower. There are 26 changing modes. In units of each mode variance the c5 covariance on the forward boundary is

    [ 1     r/2 ]
    [ r/2     1 ].

The matched reversed vacuum has the opposite cross term, since its preparation uses the inverse shear. The [checks](test_order_vacuum.py) verify stationarity in each respective free order. On applying B to the unchanged forward vacuum the incident electric variance of that mode becomes 1+2λ times its original value. Summing at 10–11 changes 5.27910048 to 11.57751247. Average the [two-word transfer](FIRST.md#derivation-from-the-earlier-calibration) over this Gaussian. A second computation directly exponentiates the two-word matrix.

To test the electric mean independently, add a flux tilt to faces 0 and 7 of +(87/35,−87/35), its negative, or zero. The resulting magnetic shear adds k=+1,−1 or 0 to the incident electric reading at 10–11. This is a circulation, preserving every divergence. The matched reversed input subtracts the complete electric kick before the shear. Correcting only the covariance misses this subtraction.

| k | Forward | Reversed, matched | Reversed, covariance only | Reversed, unchanged |
|---:|---:|---:|---:|---:|
| 0 | .49899172 | .49899172 | .49899172 | .49815208 |
| +1 | .49899172 | .49899172 | .49845713 | .49761963 |
| −1 | .49899172 | .49899172 | .49925919 | .49841848 |

Errors below .00028 per probability would resolve each unchanged-input comparison. This is a resolution requirement on simulated follow-ups.

**Independent receiver control.** At zero tilt compare the electric mean on 0–3 with that on a parked copy. Forward gives −.01251574. Reversed, the bare electric reading gives zero even for the matched launch. Its shear already happened before the active exchange, and that exchange changes no electric coordinate on 0–3. The corresponding question is instead B†EB = E+h C A⁻¹Φ, readable by allowing one supplied magnetic shear before comparing. The extra operation changes the boundary of the measurement.

This tests a cyclic change of order only. Neither a fixed preparation on the same clock nor the [simultaneous generator](RANGE.md) is covered by that equivalence. It establishes no unique joint law, travelling light, rest energy or common signal speed.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.joint_field
.venv/bin/python -B -W error -m "$m.order_vacuum"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_order_vacuum"
~~~
