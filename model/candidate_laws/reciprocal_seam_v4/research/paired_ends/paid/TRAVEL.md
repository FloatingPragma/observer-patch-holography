# Does neutral travel calibrate the motion of the charge?

**2a · With the specified cell and clock matching, the
original speed fails.** At depth eight, L measures a
phase near .29455 and a kinetic price near .32370
in the same T counts. Using the colour slope for the
charged hops brings the kinetic result to .29455.
The rest coupling is identical in both guides.

[Forecast](MOTION.md) · [Replay](spatial.py) ·
[Site check](test_spatial.py) · [Recoil reader](RECOIL.md)

## 1 · A ruler independent of the source

Use the [v4 colour turn](../../../openwave/row_28/guide_current.md)
on a periodic path of L = 8T pairs of sites. The symbol
L in the formulas denotes the period. One pair corresponds
to one step of the charged array by convention. One sweep
costs each holder two continuing counts. The marked colour
and the background carry equal charge. The turn on each
bond is aI+bX with a = (1−i)/2 and b = (1+i)/2. The
first turn pairs sites within each cell, the second across
cells. At cell phase π the sweep F is −iI. At π−q,
q = 2π/L, the relative sweep iF has determinant one
and half trace cos²(q/2).

Use a uniform random choice of the two input sites in
each cell profile. Interfere the two propagated profiles
after removing their different spatial phases. The real
comparison 2p−1 gives the normalized real trace of
the relative propagation. After T/2 sweeps it equals

    cos[T arcsin(sin(q/2)/√2)].

The short branch yields y from the angle. At q → 0
the slope per count is v = 1/(2√2). For q ≤ .004
the error relative to vT sin q is below Tq³. Indeed
|sin t−t| ≤ t³/6 and 0 ≤ arcsin t−t ≤ t³ on
0 ≤ t ≤ .004 by the derivative bounds. The reader
widens the angle by that allowance. The site check
uses both successive bond matchings on 4096 sites.

## 2a · A charge released without a phase switch

Use the [filled source](WORK.md) at depths eight and
sixteen on a periodic three-axis array. Fill the negative
band at each momentum. Only two momenta take part in
each trial, zero and k. The input is at zero. Swap the
blocks for a direct reading or split them equally for
interference. Propagate with the complete guide generator
including d at each momentum. Use k = (0,0,q) for T
and 2T, then k = (q,q,q) for 3T. Each momentum block
has 4n seats. Every other block stays stationary.
This reduction avoids constructing L³ sites. The
selectors are coherent controls across the whole array.

For each operation record tr[H(C_after−C_before)] from
the one-body generator H and occupied matrices C of
the two blocks. This computes a mean work bill for the
ideal controller. Free propagation preserves the bill.
The initial split costs half the swap because the
initial blocks are independent. At depth eight with
the colour speed the axial swap costs about .001531
on either preparation. The exit depends on phase and
can return energy. None of these switch means is an
input to the price reader.

Use seed 4077605817 with the [same count bounds](RECOIL.md).
The forecast uses the neutral signal and axial phase
alone. Changing c from π/8 to v changes only the
coefficient of the three spatial hops. It is an
explicit choice from the neutral calibration. The
three diagonal questions test that choice independently.

## Further checks on the delivered modes

These two checks extend the forecast after the axial
design. They are exploratory.

* At depth eight collect transverse momentum zero
  coherently on the planes at 0, L/4, L/2 and 3L/4.
  Sample a uniformly drawn internal seat on fresh
  copies after the initial split without recombination.
  The other L−2 longitudinal momenta each contribute
  2n occupied seats. Multiply the signed excess by
  4nL. The prediction is 1+Re[exp(iqz)Gⱼ] at plane z.
  Phase and ruler half widths δx and δy contribute
  at most j(2δx+δy) by integrating the propagator
  difference and bounding the reference phase.
  The colour guide passes 16 of 16 comparisons and the
  original passes 12. This reads a projected fringe.
  The launch has no localized point of origin.
* Take two independent diagonal arrivals at the same
  Y-positive detector after 3T. For each combination
  of blank and loaded inputs read both occupations
  after a balanced turn. For incoming probabilities
  p and r the graded determinant is pr since the turn
  has determinant of modulus one. Unmixed independent
  trials also give pr. To distinguish an interchange
  sign, interfere a swap with identity on separate
  copies. Require two occupations and the minus
  control port. The swap on the double sector is −1
  for the graded lift and +1 for an ordinary unsigned
  swap, giving pr and zero respectively. For each
  detector form the sum of both like preparations
  less the sum of the unlike ones. The graded forecast
  is the squared held Y contrast. At depth eight on
  L's delivery this gives .35652 to .35673 and the
  minus comparison gives .3566220 to .3566231.
  All four graded comparisons pass with the colour
  speed. All four unsigned controls miss. A controlled
  phase on double occupation could reproduce the sign.
  This tests the supplied interchange and its coherent
  reference. Its origin in the registered law is open.

The travelling calibration fixes a velocity in supplied
array cells per matched count. Neither the agreement nor
the phase measurement selects three spatial axes, fixes
a physical clock or changes the [rest exclusion](../SCALE.md).
