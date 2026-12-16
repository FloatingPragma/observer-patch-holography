# Can a shared choice of three directions rescue the work ratio?

**On both tested attachments, no rank-three phase calibration
makes the two immediate responses inversely proportional to
their least active work.** This tests a proposed interpretation
of the [stationary prices](STATIONARY.md). A phase change
can also excite confined motion. Failure of this test leaves
other ways of measuring free recoil open.

[Interval calculation](certificate.py) · [Independent test](test_visitor_work.py)

## What would the observers compare?

Use [entry 1235](README.md) with the spoke at 3 and repeat
with it at 2 ([registration](GEOMETRY.md)). For each stock
use its least stationary ray at the start of the period.
This is a calculated comparison on supplied rays. The
filtered lower counts do not establish this preparation
for both stocks.

Before each matching use a fresh copy evolved up to its
start. The holders apply phases ±t fᵢ on finding the
visitor at i, coherently without recording its location.
Measure the immediate change in active generator mean
from electric prices and exchange signs. Average the two
signs of the command and the three starts. There is no
subsequent evolution in this meter. A constant f does
nothing. Supply an independent choice of three profiles,
the same for both stocks, and allow every real linear
combination. Independence is modulo constant profiles.

For edge e with ends i and j let r and r′ be the odd
exchange probabilities before and after a π turn at i
on separate copies at its service. Write cₑ = π(r′−r)/12.
The mean work increment for profile f is exactly

    ΔW(t) = Σₑ cₑ [1−cos(t(fᵢ−fⱼ))].

The field is diagonal and unchanged. The only exchange
terms that change connect the visitor at the two ends.
Averaging opposite commands multiplies this interference
by the cosine. A π turn reverses it. The price per odd
sign is π/2 and each edge occurs once in three writes.
Thus the second derivative at zero is the sum of cₑ
times the squared differences. No numerical differentiation
enters the bound.

## A direction that must fail

For a common inverse-price response the ratio of colour
to lower second derivatives must equal the ratio of lower
to colour work in **every** direction. This follows by
multiplying each response by its own work and asking for
the same quadratic form. The test allows that form to be
anisotropic. It uses the active zero and a common phase
per unit command.

| Parent | Upper bound on response ratio in some direction | Required ratio exceeds |
| --- | ---: | ---: |
| 2 | 3.78 | 6.02 |
| 3 | 2.08 | 7.28 |

All six coefficients for each stock are positive. On
at least four edges the colour coefficient divided by
the lower coefficient lies below the listed bound.
Demand zero difference on the other two edges. These
are just two homogeneous conditions on three controls.
Some nonzero combination satisfies them. Its differences
cannot all vanish since the guide is connected and the
profiles are independent modulo constants. The resulting
ratio is a weighted mean on the remaining edges with
nonnegative weights and a positive denominator. This
proves the exclusion for every such choice of profiles,
including any three coordinates assigned to the holders.

The [replay](experiment.py) with `--audit` lists the
coefficients by edge. It uses the squared norm of the
difference from the exchanged vector divided by four for
each odd probability. Each coefficient is an expectation
of a difference of two projections times π/12. Its error
from the [column enclosure](STATIONARY.md) is below
10⁻⁶ including rounding. The ratio check uses outward
bounds on the prices and coefficients. A separate dense
calculation on the [vacant guide](GEOMETRY.md) compares
finite phase changes directly with the cosine prediction.
Using either line twice removes the exclusion.
