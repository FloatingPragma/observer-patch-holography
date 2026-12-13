# Can work crossing the boundary weigh the nine?

**[What can moving the companion tell us about the nine?](../partner_reference/README.md)** Move the balancing stock while keeping all nine charge cuts fixed. If the remaining field pays for that entire change and the nine pay for their cuts, the neutral nine cost at least 0.008880 more in stationary field units. Seven placements fix that contribution under the stated response rule. An unmeasured cost carried by the stocks can still reverse the mass order.

**A common local comparison orders all four pairs.** After removing radiation, the stationary field work on the neutral nine exceeds that on the positive nine by **at least 0.02255**. This holds even if each shared contact divides its work differently and nonlinearly. The conditions are below. Including the entire exterior reverses the order on B.

**A six-record check separates this price from recoil.** A current of work changes direction on a strip crossing the formation. Keeping just the two ends can even predict the wrong sign. Including the sides explains the full change on every ordinary branch. An extra charge exchange is detectable on a control copy. This closes a local field comparison. Identifying the measured regional work with the isolated mass of the nine remains open.

[Readings](result.json) · [Exact replay](study.py) · [Electric-only check](test_study.py) · [Previous closed comparison](../relative_motion/README.md)

## What the observers compare

Use observer 0's Level 1 enrolment, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The enrolment is archived. The preparations and follow-up readings are simulations on fresh copies. Use the [ordinary sources A and B](../../row_13/isolated_groups/README.md), prepared colour determinant, balanced gradient, common transverse vacuum and immediate consecutive services. The replay checks both orders, all 48 signed colour terms and all 16 outcomes. A uses 50→53, 56→40. B uses 72→54, 50→51. Compare occupied sites, connected triples, colour comparisons and individual charge cuts on identification copies. Both first outcomes stay within the nine. Hold this first letter fixed. The second L gives the neutral nine N and a neutral companion. The second U gives the positive nine P and a negative companion at 40 or 51. The full inventory is identical. Compare each pair before averaging. Every record counts.

Start at completion of both openings. The holders compare equal counts on their continuing records with [c2–c6](../../../SPEC.md#declared-construction). Later single and vacancy services are quiet. Record mean electric readings E in raw thirds, with reciprocal signs at opposite endpoints. These are estimates on independent copies conditional on the same sharp material reports. For face boundary C and capacities A, reconstruct B at count n from E at n and n+1 by solving

    C B' = (E' − E)/h,    Σ A_f B'_f = 0,    B = B' + h A⁻¹ Cᵀ E,    h = 1/3.

The constant face mode is fixed by preparation. The connected dual has rank 26. Use age seven for the last reconstruction. The electric-only check uses a second-order propagation and this inversion. All work products below are excesses above the matched vacuum. Conditional on each outcome the writes displace that vacuum and the free step preserves its covariance. Thus differences of symmetric quadratic expectations equal products of the means. Using unconditioned mean fields would lose the fluctuations between outcomes.

## A bound independent of how two endpoints share a bill

The divergence D gives q = D E at every age. Recover the unique stationary field g with Dg = q, Cᵀg = 0. On this connected sphere it is the orthogonal projection onto the gradient space, with g = Dᵀ(DDᵀ)⁺q. Any remaining field E−g has zero divergence. It and B carry the radiation. The stationary work on contact j is gⱼ²/18 in the [calibrated field units](../../row_02/closed_field_work/README.md). The whole conserved quadratic form splits exactly between the gradient and the radiation. Locally the cross terms matter, so isolate g before squaring. This uses the measured companion throughout.

Count the whole bill for contacts within the nine, zero outside. At each of seven crossing contacts let the two endpoints share that contact's stationary work. Require nonnegative shares summing to the bill, each nondecreasing with the magnitude of the stationary reading at fixed polarity. Use the same functions across N and P. They may depend on the contact and polarity. With x and y the two outward readings, the difference in the inside share lies in

* [min(0,d), max(0,d)] for xy ≥ 0, with d = (x²−y²)/18,
* [−y²/18, x²/18] if the polarity flips.

The first bound follows by monotonicity at both ends, the second by nonnegativity. All endpoints of these intervals are achieved by giving the entire bill to a chosen end per polarity. Add the fixed internal difference. The bounds are sharp per pair. The replay uses exact rationals and the tests enumerate all 256 extreme allocations per pair.

| Layout and first letter | Internal N−P | Smallest local | Largest local | Whole N−P |
|---|---:|---:|---:|---:|
| A L | .148666 | .037605 | .220868 | .002039 |
| A U | .150954 | .041501 | .232349 | .018740 |
| B L | .136442 | .028029 | .207819 | −.004926 |
| B U | .134674 | .022556 | .205820 | −.014068 |

These are rounded expectations. Simultaneous errors of .0001 per endpoint's squared-work comparison and per internal difference give at most .0015 on each bound if the measured polarities are fixed. This is a precision requirement. No sampling accuracy is claimed.

## Who gains work on the six free steps?

Use one concrete symmetric share and retain all transient fields. With b̄ = (B+B')/2, the signed work assigned to a seam or face and the current from the face to that seam are

    Gⱼ = Eⱼ (Eⱼ − h(C B)ⱼ)/18,   H_f = A_f B_f²/18,
    Iⱼf = Cⱼf Eⱼ b̄_f / 9.

Their sum over seams and faces is the conserved work. The step gives G'ⱼ−Gⱼ = h Σ_f Iⱼf and H'_f−H_f = −h Σⱼ Iⱼf directly. For example the second electric factor at the next count is E, and E'−(E−hCB) = 2h C b̄. These identities hold for arbitrary inputs. The polarized local terms can have either sign. For the nine let wⱼ be the fraction of seam endpoints inside and w_f the mean such fraction around the face. Then the gain per h of weighted work equals Σ(wⱼ−w_f)Iⱼf. Only straddling incidences contribute. The exact replay checks all 105 seams, 27 faces and the weighted cut at every step. On A UU the region loses .227689 while the total stays .932570.

## Check a direction, including the sides

Allocate half each shared seam's G to its two faces. Its directed work current from f to g is Cⱼf Eⱼ(b̄_f+b̄_g)/18 by the incidence equations. Consider the ordered strip of unit faces 23,24,25,16 and their successive shared contacts 48–51, 53–55, 73–75. This is a local directional probe distinct from the full cut of the nine. Let eᵢ be the shared E oriented by the earlier face, bᵢ the face value, aᵢ the sum of the other oriented E around the face, excluding both strip contacts. Number from zero with e₋₁ = e₃ = 0. Define

    P = Σ eᵢ (b̄ᵢ+b̄ᵢ₊₁)/18,    S = Σ eᵢ (aᵢ+aᵢ₊₁)/18,    F = (b₀²−b₃²)/18.
    P'−P = h [ F' − (S+S')/2 ].

Indeed b'ᵢ = bᵢ−h(eᵢ−eᵢ₋₁+aᵢ) and e'ᵢ = eᵢ+h(b'ᵢ−b'ᵢ₊₁). Replacing b̄ with b in P gives P+hS/2 since adjacent electric products cancel. Its step difference is h(F'−S) by telescoping the magnetic squares, proving the prediction. The end and side records require no interior magnetic readings. They share electric inputs with P. These are consistent observations of one step, with no independent measurement of mechanical momentum assumed.

On A UU the change through count six is **−.060661**. Using just the ends gives **+.014035**. The receipt also resolves the change using the same measured b̄ against four electric contributions in order. Radiation E−g gives −.011803, the original LL gradient −.051223, relocation within the nine +.012061 and transfer to the companion −.009695. The latter two are the stationary differences UL−LL and LU−LL. Linearity in q makes this split exact. Omitting the companion term produces a false residual. B UU gives **+.046644**, including +.027787 from companion transfer.

On separate A copies book one exchange on 53–55 at count three, inside the same triple. Its electric write d is 1 or 4. Read immediately on either side, before any further free step. The change of P is −d [b₁+b₂−h(a₁+a₂)/2]/18 because the central contact has negative orientation and the side fields stay fixed. The work change is (2dEⱼ+d²−hd(CB)ⱼ)/18. On A UU the predicted jump is **−.082921** for **+.117689** work. Even the quiet LL control jumps by −.000586. This is a supplied exchange. With errors at most .00001 each in P, S and F the six-step balance costs at most .00006, well below those controls.

## Why this leaves the mass test open

A candidate rest price equal to regional stationary field work would always have the observed local ordering here. The endpoint rule is a substantive hypothesis. The complete measured field includes the exterior and interactions. Also, adding 0.1 times each holder's raw charge to a proposed local price leaves the complete price unchanged and leaves every free regional gain unchanged. This reverses every local gap above by subtracting .3 from N−P. Such a reassignment lies outside the nonnegative work shares. Charge transport through a cut would bring its corresponding offset current. A common full work reading alone cannot choose the assignment. [Offset comparison](../independent_offset/README.md)

The [transported force comparison](../../../../../../Lean/Geometry/TransportedChargeForceLaw.lean) requires transport. The [mass shell](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) requires a calibrated kinetic energy and momentum for the same identified excitation. Here P is directed work flow. The zero free residual applies to these currents, their field accounting and these preparations. It excludes inferring a further impulse from this mismatch. It does not exclude other motion. A decisive next comparison would independently measure two recoil increments of the same tagged nine while recording both the above radiation and the momentum of the balancing receiver.

From the RER root run

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.boundary_recoil
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -o consider_namespace_packages=true -q --pyargs "$m.test_study"
```

Omit `--mounted` for the pinned local chart.
