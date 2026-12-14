# Which price can the observers recover?

The [source](FIELD.md) fixes the voltages and the [route code](SPIN.md)
fixes two spin inputs. On every copy the twelve rim holders and stores
18 and 24 retain their own sequence of records after an identified
release. They compare the same counts, including waits. The unit is
one radian of generator phase per matched count. Multiply by six for
the [v4 work convention](../../CELL.md).

## Motion predicts a price

For a single lower let D be the diagonal of the 48 cable squares summed
and divided by 108 at each position. The [static release](release.py)
uses H = D + g BᵀB with g = π/4. The rows of B subtract adjacent rim
inputs including 11 and 0, with zeros at both stores. The internal
route energy adds a common price on the selected code. Suppress that
constant when comparing one position with another.

Write the two rim field prices as c ± d with d positive. Which
parity is higher is measured separately. The six cells consist of
adjacent even and odd holders. In a pattern of pitch k = 2πj/6
between cells, the diagonal entries relative to c+2g are ±d and
the upper off-diagonal is −g(1+exp(−ik)). The frequencies relative
to the centre are ±W, where

    W² = d² + 4g² cos²(k/2).

At k = π the hopping vanishes. The alternating odd and even signals
are exact stationary modes. Near that pitch the squared frequency
has quadratic coefficient g² in phase per cell. The inferred
inertia d/g² is .00500339 to .00500364 in that convention. A cell
pitch has no laboratory length calibration here.

For the motion comparison occupy the odd roots and read the matching
even port. A resolved route at each root suffices. Another filled
route contributes a second copy, separable by its analyser. At
counts t = 1 and 2, the transfer probability is

    P(t) = (W²−d²) [sin(tW)/W]².

Take j = 2 and 1, giving squared coefficients 1 and 3. Their rates
are .49999834, .99998456 and .95635861, .16692846. Each ratio
P(2)/(4P(1)) = cos² W determines W on (0,π/2). The declared gain
and field bounds put these two pitches there. The
[reader](../filled_arms/meter.py) also checks absolute transfer.
Its two arguments are the rates and a numerical allowance of
10⁻¹⁰ per computed probability. Eliminating g gives d in
[.00308634, .00308650]. This interval excludes sampling error.
The small difference of squared frequencies makes this method
sensitive to finite counts.

## Read the work of one additional lower

Occupy every negative line with both routes. There are twelve
occupied inputs. Two further lowers occupy one spin input each at
18 and 24. A controller moves one stored input to the upper
stationary port for addition. In a separate preparation it moves
one lower stationary input to the vacant spin direction at the
other store. The rim load changes by +1 or −1. A closed cut around
the rim has charge change −1 or +1 because each transferred lower
changes the outward sum by three thirds. The store cut compensates.

On separate copies read all field squares, the odd eigenvalue flags
of the link exchanges and the returns of the route turns. Sum the
squares divided by 108, twice g times each odd probability and the
[route price](SPIN.md). Within the fixed contact interval this total
is conserved. The [full calculation](spin.py) prices the occupations
in 140 single-track dimensions. Its measured mean on every bank
agrees with the generator trace over the occupied inputs. The
norm of the part taking occupied modes outside that space is below
10⁻¹¹ at the computed settings. In the exact spectral preparation
this part vanishes. The filled determinant then has a sharp total
energy.

For the reference bill, transfer between the same store and each
sharp rim position in turn and average. All positions have two
exchange contacts. The average rim reading is C = c+2g before
adding the common internal price. With store readings a and b
in the same convention the comparisons are

| Change | Raw price | Ordinary transfer | Difference |
|---|---|---|---|
| Add | C+d−a | C−a | d |
| Withdraw | b−(C−d) | b−C | d |

At a = 209/810 and b = 172/405 the raw readings are +1.67172225
and −1.49888275. Swapping stores gives +1.50505559 and −1.66554941.
The calibrated difference remains positive for both. The
[scalar identities](Reading.lean) check this subtraction.

## A clock without a paired excitation

The [interferometer](clock.py) measures a lower against the same
parked lower in a coherent split. For alternatives x and y, prepare
(x+y)/√2, wait and project onto (x+zy)/√2 with z = 1, −1, i, −i
on fresh trials. Keep every failure. Subtract opposite outcomes in
each pair to obtain the real and imaginary parts of the phasor
exp(i(Eₓ−Eᵧ)t) for stationary inputs.

At delay 2t compare the active signal with its store. At delay t
compare a sharp even input with that store, then a sharp odd input,
both with hopping disabled. At delay 2t measure the odd against
the even mode on an independent neutral upper and vacancy using
the [registered one-edge release](../../dynamics.py). Its phasor
measures the kinetic difference 2g. Divide the first phasor by the
product of the other three. The result is exp(±2itd). The four
preparations use a single lower or a neutral dimer. Neither the
other stationary charge nor the motion fit enters the clock.
The calibration assumes the same kinetic coefficient on the charged
and neutral comparison. Detuning the charged gain by one percent
reverses the positive clock offset while the motion fit preserves d.

Use delays 1, 4, 16, 64, 256, 1024. The two parities and two stores
give 384 binary settings. For each donor orientation, seed 311
generates 100,000 independent binomial trials per setting from
the finite probabilities. At risk .01 use the simultaneous allowance

    ε = √[log(2·384/.01)/(2·100000)] + 10⁻¹⁰.

Each complex difference has error at most 2√2 ε. Under unit
visibility add four angle errors asin(2√2 ε). Start with a signed
offset between −π/2 and π/2. Keep a delay only when exactly one
lift intersects the preceding interval. For odd donors, at store
18 the positive interval is .0030455 to .0031284. Store 24 gives
.0030441 to .0031271. The declared 99% coverage is per orientation
and assumes the calibrated settings. A long delay by itself fails
the lift test.

## A prediction after a local turn

Before looking at the local response, the [pulse reader](pulse.py)
takes only the two moving rate pairs. Reverse the amplitude at one
occupied stationary holder in both the charged trial and its
reference. Keep the whole load distribution in the mean, including
the two stores. Since the spectators agree, the difference propagates
as the signed probability of a single disturbed wave. The pulse
subtracts twice its local component. At the original holder the
predicted magnitude is

    |exp(−idt) − (2/6) Σⱼ [cos(Wⱼt)−i d sin(Wⱼt)/Wⱼ]|² / 6.

Complex conjugation gives the same answer for a hole. On the other
parity the sum is Σⱼ [1−(d/Wⱼ)²] sin²(Wⱼt)/9. These include the
unused pitch zero. The operator error after removing the common
phase is bounded by the half-width of d plus twice the half-width
of g. Integrating the difference of the propagators multiplies
this bound by t. It bounds the probability error of either projector.

At counts 1, 2 and 127 the home readings are .00052330, .43120149
and .12056057. The [tests](test_scale.py) cover six counts and both
charge signs. A missing pulse preserves the calibration rates and
fails the first prediction. The [full route test](test_spin.py)
also checks the comparison on the spin-carrying tracks.

## What remains indistinguishable?

A uniform controller price on every occupied rim input changes the
raw loading bill and its phasor. It cancels in both calibrated
differences. The [offset test](test_scale.py) gives a concrete
example. The measurement does not determine that absolute price.
The energy required to run the controller, prepare the detector
and switch the exposure is outside the static comparison.
