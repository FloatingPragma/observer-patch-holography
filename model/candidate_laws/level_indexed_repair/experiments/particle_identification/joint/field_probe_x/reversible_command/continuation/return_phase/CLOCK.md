# One proposed clock for the optical detector and gravity fork

**The repeated optical measurement fixes an issue at one third of an issue–receipt pair. The undisturbed gravity marks would put it at one quarter.** This tests one common affine clock and stationary transit along repeated links. Both rates follow from actual ticket counts. No seconds or reconstructed distances enter.

[Plan and previously known arms](CLOCK_PLAN.md) · [Optical record](README.md) · [Gravity experiment](../../../../../../source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/README.md) · [Integer inequalities](ClockFit.lean) · [All dates and fits](clock.py)

### 2b · Calibration before transfer

After an event assign the observer date $xI+(1-x)R$ for cumulative issues $I$ and receipts $R$, with $0\le x\le1$. Give each observer its own origin. For each matched payment compare receiver date minus payer date. On one directed contact in one preparation, take the largest such difference minus the smallest. This spread cancels both origins and any constant directional delay. We report the worst spread over the stated contacts. A nonzero result can reflect different clock rates, service delays or variable transit.

**Particle instrument.** On the four-worker detector one recurring cycle under Z drive makes Z = 33358343 pay 21 times and receive three times. N = 33358336 pays and receives nine times each. These same contacts repeat, in both directions. Any persistent rate mismatch accumulates unbounded lag under repetition. Bounded lag therefore requires $21x+3(1-x)=9$ and $x=1/3$. In this convention one N issue and receipt together take as much time as three Z issues. The two observed cycles attain lag spread at most 4/3 on every recurring preparation. Across those preparations this bound is sharp.

**Gravity comparison.** The near ring release from 15, after two jobs with a vacant source, gives 19 marks at Y (…788051) from F (…788054). On each of the first seven gaps F advances three issues while Y advances one receipt. Stationary transmission over those gaps would require $3x=1-x$. There is no positive common rescaling satisfying both rate tests. We tested the full 19 marks for both preparations, both guides, near and far forks and widths 14 and 18. Each fork uses its own physical donor and receiver.

| Dated comparisons | Optical value $x=1/3$ | Quiet fork value $x=1/4$ |
|---|---:|---:|
| Optical N↔Z, worst direction and opening | 4/3 | 7/2 |
| Gravity ring with occupied source | 17/3 | 3/4 |
| Gravity vacant ring and both bypass controls | 5 | 1 |

Thus the discrepancy persists on the far panel and across widths. It would be circular to use the quiet near segment to define every optical date. The detector and the motor perform different work between common events.

### Exact bound if one fits both finite records

Normalize one issue plus one receipt to one. Each lag difference is affine in $x$. The following pairs of actual payments suffice for lower bounds. Indices start at one on the named direction, after setup.

| Record | Later-listed lag subtracted from first-listed lag | Difference |
|---|---|---:|
| Aligned detector, no prior admissions, Z→N | 2 minus 1 | $2-2x$ |
| Same | 4 minus 8 | $-2+10x$ |
| Same | 11 minus 1 | $10-26x$ |
| Near ring, vacant, motor→fork | 10 minus 8 | $3-8x$ |
| Far ring, occupied, motor→fork | 5 minus 19 | $-13+54x$ |

The first two lines intersect at $x=1/3$ and give the optical minimum 4/3. The final two intersect at $8/31$ and give the gravity minimum $29/31$. Rows three and five intersect at $23/80$ and force the joint minimum **101/40**. The [verifier](clock.py) checks the matching upper bounds on every transfer, with rational arithmetic. [Lean](ClockFit.lean) verifies the lower bounds, uniqueness and rate incompatibility after clearing denominators. The joint minimizer applies to this finite observation window only. It would drift on continued optical operation.

This leaves room for clocks responding differently to different operations, locally calibrated rates and unequal waiting or propagation times. The optical class remains readable on the two local books. Inferring an invariant propagation speed, gravitational delay or inertial mass from those dates requires a further calibration.

Run `python3 -IBS clock.py` here and `lean +leanprover/lean4:v4.29.1 -DwarningAsError=true ClockFit.lean`.
