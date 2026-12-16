# Can outside observers tell how much work the field received?

**Yes, without seeing either transfer.** On the [two returned preparations](paired_work.md)
the same exterior instrument recovers both currents and the opposite signs
of the work. It needs no run with the exchanges removed. Unknown incident
fields cost two more field records. The last one is a single comparison
at Y→X, 1597177786→1597177765.

[Receiver links and readings](hidden_face.json) · [Decoder](hidden_face.py) ·
[Tests](test_hidden_face.py) · [Finite identities](HiddenFace.lean)

## 2a · What each receiver writes

Use the same Level 202 registration, release `20261203-electric-seams-v1`,
seed 2026120202, shot zero. The record gives both manifest SHA-256 digests.
These are simulated follow-ups on one draw. The [launches](paired_work.md)
supply the changed stocks, fluxes and appointments. After one free field
write the contacts BK and DL add an unknown current j. After the second
write they take it back. No other contact acts. A positive W is energy
gained by the field over both changes, in the [declared units](rail_work.md).

At each of fourteen other links the two holders compare oriented
electric readings in thirds. None is B, K, D or L. Each counts from
its own launch and reports changes between consecutive field records.
A stable additive zero cancels. Supply a common gain, directions,
unambiguous matching of appointments and the registered face map.
No elapsed seconds are assigned to those records. Matched copies can
be read at separate stops. The decoder never receives the incident
field, the contact stocks, a blank, or the material sign rates.

| Launch | Inferred BK, DL jumps | Inferred field work W | Difference pulse ℰ | W/ℰ from outside | From material rates |
|---|---|---:|---:|---:|---:|
| I | +3, −3 | −1/36 | 1/18 | −1/2 | −1/2 |
| II | +3, −3 | +1/36 | 1/18 | +1/2 | +1/2 |

The last column uses the independent [odd and hop probabilities](paired_work.md)
at the contacts, including a blank. Both methods share the law and
preparation. Only the field calculation below uses the exterior records.

## Why the invisible face can be eliminated

Write C for signed face incidence, A for the diagonal of face sizes,
H = 1/(9A), U = 2I − HCCᵀ and z = b/(3A) for integrated magnetic
reading b divided by three times the face size. The free step writes
z′ = z − HCE and E′ = E + Cᵀz′. With s = HCj this gives

    z₂ = U z₁ − z₀ − s
    z₃ = U z₂ − z₁ + s
    z₄ = U z₃ − z₂.

Each exterior increment is a difference of two z entries. The fourteen
links span a tree on fifteen faces. Recover their differences relative
to face 6 separately at every stop. All edges of face 7 touch the excluded
holders. Set its missing value to zero only in functionals proved blind
to it. The [weighted chart](rail_flux.json) gives U₃₇ = U₆₇ = U₈₇ = 1/9.
Face 6 touches 7 twice and has size two. The other face o at YX has
Uₒ₇ = 0, and U₇₇ = 4/3.

Use eᵢ for a coordinate row. For i = 3,8 let ℓ = eᵢ − e₆.
Both ℓ and ℓU ignore face 7 and the arbitrary common offset.
Read sᵢ = ℓU z₁ − ℓ z₂ if z₀ is uniform. For an arbitrary start use
sᵢ = ℓ(z₃ + z₁) − ℓU z₂. The two currents are j_B = −9s₃ and
j_D = 9s₈. Only s₃, s₈ and s₇ = −s₃−s₈ can be nonzero.

For the work define p = e₃ − eₒ, t = eᵢ − e₇ and four rows

    b = −20p       a = t + tU − bU
    d = −9p        c = t − dU.

Here b is a row, distinct from the integrated reading above. Each row
sums to zero and vanishes on face 7. For instance (t+tU)₇ = −20/9
and (pU)₇ = 1/9. The [Lean identities](HiddenFace.lean) give Tᵢ =
t(z₁+z₂) by either of the following rules.

    uniform start    a z₁ + b z₂ + (b−t)s
    arbitrary start  b z₁ + (a−d) z₂ + (b−c) z₃ − d z₄ + (t−b)s

Only d needs the fourth record. The oriented YX increment is −p z₄.
With χ = 1/108 the two opposite jumps cancel in the final electric
reading. The [booking identity](return_work.md) therefore gives

    W/χ = −(Cj)ᵀ(z₁+z₂) = j_B T₃ − j_D T₈
    ℰ/χ = (Cj)ᵀs = [j_B² + j_D² + (j_B−j_D)²]/9.

## Which readings are necessary?

The two rules use respectively 14+5 and 5+14+7+1 nonzero increment
coefficients across dates, counting each link once per date. We have
a lower bound on **dates** for arbitrary real incident fields with
only exterior increments. This bound allows every exterior link.
[Calibrated electric zeros](exterior_zero.md) can instead give three
dates. Certifying the [resonant return](free_return.md) separately
permits a [single absolute stop](return_six.md) on another panel.

On a finite closed connected dual let h be the unit vector at 7 minus
its area-weighted mean. Choose x = Cᵀφ with HCx = h. Such a φ exists
because CCᵀ has only the constant null direction. Circulations
preserve all charges. Shift the initial E by x−Cᵀh and z₀ by Uh.
This preserves total magnetic flux. At fixed impressed currents the
changes in z₁ through z₄ are h, 0, −h, −Uh. Every exterior increment
is unchanged through date three, yet W changes by −6χ for the currents
above. YX changes by 1/9 at date four. With z₀ held at zero instead,
shifting E by −x hides the first record and changes both Tᵢ by −20/9.
These witnesses allow arbitrary launches. A known finite menu of
preparations, absolute readings or constraints on the contacts can
require fewer dates.

## Controls and resolution

* Add 3 to the initial integrated reading on face 3 and −3 on face 7
  in I. The short rule gives a false BK jump of −6. The four records
  recover +3 and the directly evaluated work 23/324.
* Delay the undo by one field record on I. The two current estimates
  disagree, (+3,−3) against (0,0). This tests the timing assumption.
  Separate linear probes check unequal and fractional currents without
  assigning them to stocks.
* For the two table entries, independent worst-case absolute errors
  **per increment** strictly below 9/3583 or 9/5455, respectively for
  the short or long rule, suffice to recover the integer jumps by
  rounding and the sign of W. The exact sums of absolute coefficients
  for either jump are 109/2 and 145/2. With rounded jumps as multipliers
  and unrounded Tᵢ, the sums for W/χ are 3583/3 and 5455/3. Compare
  against half a current unit and |W/χ| = 3. A bound per absolute
  reading must allow for both ends of the difference.

## 2b · What remains for gravity

Outside observers and material detectors can agree on a signed change
of field energy. Identifying the stress of the complete preparation
also requires accounting for the apparatus. OW-26 still needs the
implication from a measured source to changes in independently
reconstructed ranges or clock rates with the required radial dependence
and strength. No response of a metric enters this decoder.

Reproduce with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.hidden_face`.
