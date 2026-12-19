# Can two loops have a negative magnetic response?

**Yes on all four L3 histories, even for loops that share a
single link.** Observers estimate the second derivative of the
magnetic energy from the real parts of their loop readings. The
average over all hexagons is positive. Some pairs respond with
the other sign. That distinction matters for interpreting a
change of signal strength as a change of geometry.

[Reader](negative.py) · [Measurements](negative.json) · [Checks](test_negative.py) · [Launch comparison](PLAN.md)

## 1 · Which observations enter?

Use the eight included L2 and the four L3
[complete unpulsed Spindle histories](../outside_survey/REPLAY.md).
The receivers are homes 0 and 319 at L2 and 0 and 1279 at L3.
Both verify the same active deliveries. Use the originating
homes' active labels, calibrated to $\pi/(6\log 3)$ modular
units per write. Count each loop answer once. A matching copy
can verify it. This comparison cannot distinguish Loom from
Spindle at identical bookings because their hand answers have
no influence on the loop readings.

| Manifest | SHA-256 |
|---|---|
| [Spindle L2 sample](../conditional_entropy/spindle.json) | `60387bd7af392ac3c32bea115c64988114cf914d4c637d4ad2f3a92346c12aee` |
| [Spindle L3 in 20261219-settled-v1](../seal_survey/pins.json) | `92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9` |

## 2a · Which change does a loop measure?

Let $A,B$ be the three-level and two-level traces of a
hexagonal loop in the [magnetic force law](../../unison_loom/connection.py).
Put $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$. Varying a
link by the central phase $\exp(tY)$ gives signed loop angle
$x=\pm t$ according to traversal. Every allowed link commutes
with $Y$. Holding all other controls fixed, the loop's
contribution to the [calibrated potential](../../unison_loom/ACTION.md)
is

$$
 V(x)=1-\tfrac15\mathrm{Re}\big(Ae^{ix/3}+Be^{-ix/2}\big),\qquad
 V''(0)=\tfrac16 K,\quad
 K=\tfrac{2}{15}\mathrm{Re}A+\tfrac3{10}\mathrm{Re}B .
$$

Here $K=1$ at the identity. The measured combination $\widehat K$
of the [two real reports](../../unison_loom/law.py) has conditional
mean $K$ and error variance $3[(2/15)^2+(3/10)^2]=97/300$.
This uses the supplied independent Gaussian meter errors.

Choose two hexagons at one label. The central link angles
along a connecting path can be varied so their oriented
loop sums change by $+t,-t$ at its ends and zero elsewhere.
Every interior loop on the path gets cancelling changes.
Equivalently, the incidence matrix of the connected graph of
loops has the zero-sum subspace as image. Loop reversal leaves
$K$ unchanged. For neighbours one link suffices. The quadratic
response along the path is proportional to the **sum** of
the two $K$ values. A negative weighted average of pair means
forces a negative direction somewhere. It need not identify
which individual pair. These variations test a mathematical
implication of the reported traces. No altered history or
additional probe enters the count.

### Choose weights without seeing the tested answers

Calculate a forecast $p$ for each loop using only the first
reported opening differences, the geometry and subsequent
transactions available before that loop's reading.
[The field calculation](../field_transfer.py) advances the
full link and electric update, including the loop force.
The [weight function](negative.py) takes no loop readings.
The independent report errors enter only in the final sum.
Even if the calculated trajectory drifts across machines,
the conditional error calculation for its chosen weights
holds. All estimates use the original delivered reports.

* **Sorted pairs.** At each label sort the 150 L2 or 630 L3
  hexagons by $p$ and pair consecutive entries. Use weight
  $\max(0,-(p_i+p_j)/2)$ on the pair mean.
* **Neighbours.** Use the same weight for every adjacent
  hexagonal pair. Add all its incident weights at each
  hexagon before calculating the variance. This counts the
  common noise of overlapping pairs exactly.
* **Uniform.** Give all hexagons equal weight. Also check
  a selection using earlier answers alone. At every odd
  label select the 2, 10 or 20 lowest $\widehat K$ values
  and average the answers at those positions on the next
  even label, if present. This uses the entire history.
  Neither its even-label errors nor those of the other
  comparisons affect future transactions or the stop.

For total weights $w_i$ at distinct loop reports, estimate
$\sum w_i K_i/\sum w_i$ by replacing $K_i$ with $\widehat K_i$.
The standard error is $\sqrt{(97/300)\sum w_i^2}/\sum w_i$.
The windows start at label one and end at 24, 48, 80 or 128,
clipped at settlement. For 12 histories, three readings per
window and three sizes of the odd-label selection, use
$\Phi^{-1}(1-0.01/(2\cdot180))=4.031$ standard errors on
either side. The simultaneous 99% detector bounds cover
these specified comparisons under the error model. This
archive was inspected before the family was fixed. The
bounds do not account for the wider search for a detector.

### Recorded signs of the response

The table gives weighted means with one standard error and
the upper end of the simultaneous interval. L3-2804 ends
at label 112.

| Delivery | Sorted through 24 | Upper | Neighbours through 128 or stop | Upper |
|---|---:|---:|---:|---:|
| L3-1804 | −0.235 ± 0.037 | −0.087 | −0.106 ± 0.014 | −0.048 |
| L3-2804 | −0.223 ± 0.042 | −0.054 | −0.128 ± 0.022 | −0.038 |
| L3-3804 | −0.225 ± 0.038 | −0.074 | −0.113 ± 0.017 | −0.045 |
| L3-41004 | −0.243 ± 0.038 | −0.089 | −0.129 ± 0.017 | −0.061 |

At 48 labels or stop the sorted test resolves a negative
direction on four of eight L2 histories. The adjacent test
resolves one L2 and one L3 history there. At 24 labels it
resolves none. Every uniform estimate resolves a positive
mean. No earlier-answer selection resolves a negative mean.
The [full tables](negative.json) separate predictions, observed
values and standard errors.

## 2b · What this excludes

For vacuum Maxwell theory with a fixed positive action unit,
positive lapse and spacelike slices, a pure magnetic variation
at fixed geometry and electric displacement has positive
quadratic energy for any nonzero magnetic variation. In an
orthonormal frame the second variation integrates the positive
lapse times $|\delta B|^2$ against proper spatial volume. The
shift term is linear in $B$ at fixed electric displacement.
The same sign holds for one magnetic component in two spatial
dimensions.

The data challenge identifying **every** elementary central
curl change directly and linearly with such a pure Maxwell
variation at the tested backgrounds. This needs the same
quadratic energy up to a positive calibration. An amplitude
map with nonlinear second derivatives, extra modes, a changing
background, or restriction to long waves changes the test.
The sign alone implies neither a speed nor an instability of
the full evolution. The [sky construction](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1597)
requires two current comparisons with calibrated bearings
and delays. A response of individual loops does not determine
those hypotheses or establish physical gravity.

## Replay

Use the [L3 path](../seal_survey/REPLAY.md) from the repository
root. The tests use the included L2 records and stored results.
They check a single link by a second difference of the loop
potential, the allowed curl space, the forecast without access
to the tested channels and accumulation of overlapping errors.

~~~sh
python -m model.candidate_laws.unison_spindle.optical_response.negative "$L3"
python -m pytest -q model/candidate_laws/unison_spindle/optical_response/test_negative.py
~~~
