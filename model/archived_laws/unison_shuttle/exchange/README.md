# Equal final loads leave different energy readings

**On each of eight controlled Shuttle cancellations, the two
routes give different field energies in the calibrated nonlinear
description.** At release even the total load at every single home
is identical between routes. The calculated energies stay distinct
on all 78 matching write labels from release through the last label
before a subsequent transfer changes. The gap can switch sign.

[Plan](PLAN.md) · [24 settled records](../relay/sample/manifest.json)
· [Reader](read.py) · [Every write](result.json) · [Checks](test_exchange.py)

## 1 · Match the source and control

At homes 0 and 319, use the same [delivered comparisons](../relay/README.md)
on eight L2 starts. Routes A and B annihilate the same double and vacancy
on complementary arcs, with no imposed field and zero transfer across
the ring boundary. The settings exchange selected opening reports,
an external operation. An extra exchange on an even contact preserves
A's computed energies, transfers, measured potential and work in all
eight cases. Some hand readings change. Use each origin's active write
labels, with reference interval π/(6 log 3). Include the first subsequent
write with different transfers as a separate endpoint.

## 2a · Read work and field energy

Use the [Loom convention](../../unison_loom/ACTION.md) with field step
h = 1/3, trace inner product and its specified ports, charge unit, loop
weights and nonlinear potential. The delivered chart and first opening
differences fix the initial links, with zero initial electric field by
preparation. Two endpoint copies give f, the signed gain of the lower
home per contact. The decoder applies the full nonlinear kick and drift
for these recorded currents. It uses no private field data. This
reconstructs field energy conditional on those inputs and calibrations.

Let P and B′ denote the updated electric reading and potential gradient,
E and B the entering ones. For each write the exact algebraic identity is

    H* = K + V − h〈E,B〉/2                K = 〈E,E〉/2
    W  = 〈(E+P)/2, fY〉
    R  = V′ − V − h〈P,B+B′〉/2
    H*′ − H* = W + R

R is the trapezoidal error for the nonlinear potential along this
particular drift. W uses the full kick midpoint. Applying the transfer
to E before the potential kick gives a different convention.

Each entry below is **A minus B**. At release the preceding energies
agree, so the first field energy difference equals the two preceding
work and remainder columns added together. Later entries are differences
of total energy at the indicated endpoints.

| L2 start | Release | W at release | R at release | H* at release | H* at last equal loads | H* at first changed transfer (label) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 114093 | 2 | +0.0991 | +0.0449 | +0.1440 | −0.3109 | +0.0017 (12) |
| 115093 | 2 | +0.3496 | −0.1644 | +0.1852 | −0.1153 | +0.0971 (17) |
| 116093 | 7 | −0.4533 | −0.0011 | −0.4544 | −0.2699 | +0.1588 (13) |
| 117093 | 2 | +0.6044 | −0.0218 | +0.5826 | +0.5897 | +1.3594 (14) |
| 118093 | 3 | +0.3756 | +0.1569 | +0.5325 | +0.5036 | +0.3231 (7) |
| 119093 | 2 | −0.4315 | −0.0207 | −0.4522 | −0.5773 | −0.7159 (15) |
| 120093 | 8 | −0.4423 | +0.0128 | −0.4296 | −0.7408 | −0.7556 (17) |
| 121093 | 2 | −0.6919 | +0.0453 | −0.6466 | −0.9691 | −0.7970 (11) |

**Direct checks.** The paired next-write real loop reports give the
potential difference to within 4.5 × 10⁻¹³ because matched meter errors
cancel. This uses two controlled recordings. For work, project each
current against the opening averages bracketing its write and divide
their sum by twelve. Each average has independent error variance three.
At release, matched arms then give standard error ‖f_A−f_B‖/√24. The
largest observed absolute contrast was 1.98 errors or less. No pair
clears the five-error threshold on that direct work measurement.

**Numerical checks.** Across 318 arm writes the largest absolute balance
error is below 1.3 × 10⁻¹³. Changing the loop products, exponential and
work calculation changes all reported quantities by less than 7.3 × 10⁻¹³.
Moving each initial difference one floating spacing away from zero
changes them by less than 2.9 × 10⁻¹³. The smallest absolute H* difference
on the matched interval exceeds 0.059, above the planned numerical
threshold of 10⁻⁶. These floating point checks apply on the tested windows.
The data include an initial row zero before active write one.

## 2b · Which energy accounts fail?

On L2-117093 both arcs use three contacts and even the whole write's
number of nonzero transfers agrees. Yet at release the K + V difference
is +0.9566, the H* difference +0.5826 and the midpoint work difference
+0.6044. A single function of the loads at the two ends of the write
would give the same payment on both routes. It cannot pay either
field difference, or supply W after removing the trapezoidal error.
Counting hops alone also fails on this pair.

This leaves route-dependent work, effects of the controlled openings
and other energy carriers open. No conserved combined energy, inertial
mass, stress tensor or gravitational response follows from this test.

Run `python -m model.candidate_laws.unison_shuttle.exchange.read` and
`python -m pytest -q model/candidate_laws/unison_shuttle/exchange`
from the repository root. The equal-length test uses high-end words
and a finite difference of the full loop losses for the derivatives.
