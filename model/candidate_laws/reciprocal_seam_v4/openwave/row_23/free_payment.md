# Who pays for an unbooked transfer?

**2a · The same free transfer can add 1/27 to the field invariant,
leave it unchanged or remove 1/27.** A contact measured one field
write earlier predicts which. The late contact's electric square and
exchange price are both unchanged. Their balance alone therefore
cannot explain the full field account.

[Three simulated records](free_payment.json) · [Replay](free_payment.py) ·
[Direct invariant and error checks](test_free_payment.py)

## D, E and the outside receiver Q

Use the original [eleven-home stocks and balanced tree](pulse_gap.md)
with a compensating positive at X, Level 202 r3000, release
`20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are supplied preparations. Take zero initial magnetic entries.
For c = −1, 0, 1 add c, 2−2c, 1+c signed units respectively around the
faces selected by the darts 1597177737→1597177739, 1597177732→1597177735,
1597177432→1597177435. Each preserves every charge.

D (1597177739) has a lower and E (1597177737) a positive single.
Write e for the oriented DE flux in thirds. The initial value is −2−c.
After one free field write, e = −2. Indeed the base reading −11/6 gains
[−5c−2(2−2c)+(1+c)]/18. At Q (1597177412→1597177456), the base
−1/18 gains [c+(1+c)]/18, giving c/9 from a zero start.

* **Early.** Park the faces at launch. Release DE alone. At their
  first material visit read the lower arrival rate p at E or, on
  fresh copies, the odd rate o of the full exchange including the
  electric link. Keep all trials.
* **Late.** Instead make the first field write with stocks fixed.
  Freeze the faces and exterior, then release DE. After two visits
  without an intermediate read, resume the field for one write.
  Compare Q₂ to a copy where DE stayed parked. Use independent
  copies for the late contact rates.

No whole exchange is booked. The [material step](../../SPEC.md)
couples e to e+4. At −2 the two electric prices coincide, so two
visits give exactly the swap up to phase. The output is sharp,
with e = +2. This licenses the handoff back to the field without
a choice of measurement on a superposition. Only the order and
appointments are supplied, with no conversion of the two clocks.

| c | Early p | Early o | Late two-visit p | Q₂ active minus parked | Late ΔH |
|---:|---:|---:|---:|---:|---:|
| −1 | .49976143 | .47643274 | 1 | −2/9 | +1/27 |
| 0 | .50000000 | .50000000 | 1 | −2/9 | 0 |
| +1 | .49976143 | .52356726 | 1 | −2/9 | −1/27 |

## A held signed reading

The +4 change reaches Q through [face 6](../row_26/face_price.md)
with weight −1/18. Write X = (Q₁−Q₀)/(Q₂ active−Q₂ parked) = −c/2.
A stable affine Q display cancels. For a single material visit put
r=(1/2−o)/p. With common electric and exchange coefficients χ and g,
the [independent BC launch comparison](blind_gap.md) gives
r₀−r₋₁ = 3χ/g. Withhold DE. Its early half-detuning is
d=4χ(e+2)=−4χc, predicting

    r_DE = (8/3)(r₀−r₋₁)X.

The predictions are +.04715702, 0 and −.04715702. No phase lift
is needed. A reversed Q contrast misses by .09431 on either outer
setting. For absolute errors .0001 per probability and per Q reading
in thirds, each r costs at most 1.054(.0001)/(.49−.0001) and X costs
at most .0003/(2/9−.0002). The combined forecast and readout error
is below .00093. These are resolution requirements.

## What is conserved?

During the early isolated release the mean electric price changes
by 2dp and the exchange part by g(2o−1) = −2dp. The same equality
holds at the reserved second visit. For the late release both vanish.
But the [free field invariant](../row_26/rail_work.md) contains a
mixed term. At the late handoff its coefficient on DE is
−χ(Kᵀy)DE = −χ(e₁−e₀) = −χc. Thus across the sharp transfer

    ΔH = χ[(+2)²−(−2)²−4c] = −4χc = g r_DE

in the registered common convention. The energy of the difference
field at that instant is a separate quantity, positive 16χ in every
case since the two copies differ only by the +4 electric jump.

Every late isolated DE experiment restricted to its two orders and
link has the same input, generator and output across c. Even an
arbitrary price change determined by that local process cannot cancel
a nonzero multiple of ΔH on all three. The mixed term remembers the
incoming field. An exterior, history-dependent or switching account
is still possible. The staging neither evolves faces jointly with
matter nor measures the [controller's independent work](pulse_gap.md#which-extra-comparison-would-fix-the-unit).
Scaling the entire prescribed field action leaves these readings fixed.
No intrinsic running, absolute work conversion or rest price follows.

## Outside readings without the launch menu

Allow arbitrary incident electric and magnetic fields, with a common
blank and the same sharp isolated contact. For a nonzero jump j,
two-visit transfer with certainty forces d=χj(e₁+j/2)=0 since
p₂ ≤ g²/(g²+d²). Thus the electric square is unchanged. Across the
first free field write let A be the sum of the outward readings
C→B, L→1597177785 and L→1597177741. Along with DE these form the
entire live boundary of {C,D,L}. With no intervening charge change,
Gauss gives e₁−e₀=A₀−A₁. Only DE transfers before the next field
write. Its contrast at Q is −j/18. Hence after establishing certainty,
observers away from both endpoints can recover

    ΔH/χ = −j(e₁−e₀) = 18(Q₂ active−Q₂ parked)(A₀−A₁).

Use common calibrated electric thirds. For these examples, absolute
error ε per answer costs at most 60ε+216ε² in ΔH/χ. The
[test](test_free_payment.py) also adds two circulations at dart
1597177736→1597177784 on c=−1, or initial magnetic entry 2/3 at
face 1597177412→1597177415 on c=+1. Both reverse the early Q signal
used above. The boundary formula remains exact.

For p₂≥1−δ the omitted electric-square term **on transfer** is
bounded by 2g√(δ/(1−δ)) in ΔH units. With integer e₁, j=4 and the
registered coefficients, any nonzero |d| is at least 1/27 and gives
p₂<.998. A certified lower bound above .998 therefore suffices for
exact resonance on this sharp class. A mixture with rare failed
transfers would require separate accounting.
