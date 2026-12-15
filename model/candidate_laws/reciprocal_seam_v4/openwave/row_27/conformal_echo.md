# One clock can distinguish two geometries with the same optical ranges

**Four timestamps on one calibrated clock predict a ratio of 4 or 6.25.** This is a finite discriminator for two specified signal paths. The latest colour and collision comparisons supply a proposed distance. They have no measured echo times.

[Predictions and assumptions](conformal_echo.json) · [Calculation](conformal_echo.py) · [Clock tests](test_conformal_echo.py) · [Proof of the ratios](ConformalEcho.lean) · [Common detector test](paired_ranges.md)

## From the surface to an optical prediction

In the [six-home experiment](../row_26/response_ranges.md), two triples reconstruct the same quantities from their terminal reports. A [separate two-copy comparison](../row_26/neutral_collision.md) verifies the two-mode overlap. For positive definite inputs write the half-space coordinates as (x,y,h). Squared Euclidean distance D and the normalized collision separation d satisfy

    Dᵢⱼ = 2 hᵢ hⱼ (cosh dᵢⱼ − 1).

The dimension of the record space is relevant to the surface proposal. The [two-channel calculation](../row_26/field_shape.md) forms the massless scalar two-point comparison in 3+1 dimensions from two composite readings of a regular 2+1 dimensional patch. At equal lag, in units of its exponential resolution, the predicted response is

    1 / [1 + 2 hᵢ hⱼ (cosh dᵢⱼ − 1)].

In the independent quadrature we supplied the inferred displacement in x,y and the two depths as settings. All 21 pairs were tested at both seeds 3107 and 9811 with 262,144 samples per channel. Maximum complex discrepancies were .000162 and .000194 or less, respectively. Leaving out the second channel gives a largest discrepancy above .39. This validates the transfer calculation. A shared physical length of the two instruments is an additional hypothesis. The independent [record comparison](paired_ranges.md) uses the moving guides at radius 3,000. The source experiment uses radius 13,952.

## Why two different clocks fit

Use dimensionless optical time η and radial distance χ, with c=1. Compare two conformal factors on the same optical metric,

    ds² = Ω² [−dη² + dχ² + sinh²χ dω²].
    Static de Sitter        Ω = R / cosh χ.
    Flat causal diamond     Ω = L / (cosh χ + cosh η).

For the first substitute r=R tanh χ, t=Rη in the static patch. For the second substitute t=L sinh η/(cosh χ+cosh η), r=L sinh χ/(cosh χ+cosh η) in Minkowski space. The latter is the ball map of [Casini, Huerta and Myers, equations 2.25–2.26](https://arxiv.org/pdf/1102.0440#page=12). Both give radial null slopes ±1. A finite viewing region, a hyperbolic comparison and its dimension all leave this ambiguity.

Choose the central and positive phase preparations, `centre` and `twinA`. If these correspond to a central receiver and a reflector maintained at fixed optical distance, d=ln 2. In the static metric the reflector has areal radius .6R and clock rate .8 relative to the centre. The central round trip takes 2R ln 2. In the flat comparison a line of constant χ away from the centre is a moving reflector in inertial coordinates.

## A test on one observer's records

Use one prompt, identified return along the same path. At every receipt the central observer immediately sends the next signal. Watch the reflector and verify the round-trip path separately. Let T₀ be the first transmission and T₁,T₂,T₃ the next receipts on that one proper clock. Their optical times are η₀+2nd. Remove known instrumental delays. Compute

    X = (T₂−T₀)(T₃−T₁) / [(T₁−T₀)(T₃−T₂)].

* Static de Sitter gives a central proper clock affine in η and X=4.
* The flat diamond gives a central proper clock affine in tanh(η/2). For x=exp η₀ and r=exp(2d), the four readings are affine in (xrⁿ−1)/(xrⁿ+1). Cancelling differences gives X=(1+r)²/r=4 cosh²d. For d=ln 2 this is 25/4. At x=1/4 the first three readings −3/5,0,3/5 are evenly spaced. A fourth reading 15/17 breaks the tie.

[Lean](ConformalEcho.lean) checks both expressions and affine invariance on these clock laws. R, L, a time origin and a common clock unit all drop out. For |δd|≤.02 and at most 5% relative error on each true gap, the static upper limit is 4.887 and the flat lower limit exceeds 4.996. Each of the four differences has at most the same relative error as the gaps, so allowing a factor (1.05/.95)² either way suffices. Residual turnaround, clock drift and path errors count against that budget. A scheduled sequence of stops would give a ratio chosen by the experimenter.

**Limits.** The proposed receiver and reflector still need identified signal histories with these properties. A separate static metric with constant Ω has the same central echo spacing and gives no relative clock shift. Testing .8 on the second clock would distinguish it. A successful timing test alone would leave source-induced curvature, the strength and the bearing prediction open.

[Four preparations](range_dimension.md) suffice for the test of three directions. For the clock comparison the alternatives are [three one-way pulses](clock_transfer.md) and [three interval counts](count_echo.md). The latter needs a calibrated density of events. All three tests can use the same identified central transmissions and relay records.

## Which holographic step can transfer?

The map of a spherical CFT region to hyperbolic space keeps spacetime dimension fixed. Applying it directly on a 2+1 dimensional theory yields a two-dimensional spatial hyperbolic geometry. Here we would first need the measured third translation and a common spacetime interpretation. The [AdS argument of Faulkner et al.](https://arxiv.org/abs/1312.7856) uses a semiclassical dual and a specified entropy functional on all balls to obtain linearized dynamics around AdS. [Strominger's dS/CFT proposal](https://arxiv.org/abs/hep-th/0106113) uses a boundary at conformal infinity. Neither construction identifies these finite measurement regions for us.

For this observer test the more direct lead is the [causal diamond first law](https://arxiv.org/abs/1812.01596) and [fixed-volume entanglement equilibrium](https://arxiv.org/abs/1505.04753). Compare the generator of the region's evolution with the same matter response on matched regions. The [regional tests](../row_26/member_regions.md) isolate an accessible conserved response. On a supplied reference the [entropy derivative](../row_26/frame_entropy.md) also depends on the two-mode weight. Plain charge and stock entropies fail the required positive identification on that protocol. The region's accessible algebra, edge data, proper volume and area coefficient must be fixed independently. [Gravity programme](../GRAVITY_PLAN.md)

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.conformal_echo"
# Optional replay with the pinned normal_translation.py in the carrier research worktree
.venv/bin/python -B -m "$m.conformal_echo" --surface
~~~
