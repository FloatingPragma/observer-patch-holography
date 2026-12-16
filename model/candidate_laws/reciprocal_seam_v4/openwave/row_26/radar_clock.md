# What turns a light time into a physical area test?

**Six relative clocks and two independent length changes suffice to
correct the proposed optical survey.** Even all 34 clocks in the local
extract can miss a change of spatial curvature. A separate midpoint
clock would offer a shorter alternative with two additional endpoint
clocks. These are conditional reconstruction results on a static blank.

[Finite algebra](RadarClock.lean) · [Calculation](radar_clock.py) ·
[Weights and controls](radar_clock.json) · [Checks](test_radar_clock.py) ·
[Midpoint and gradient alternatives](tip_gradient.md)

## 2b · What the observers would measure

Use the [seven markers 12356XY and sixteen chords](survey_rank.md) at
Level 202 r13952, entry 1235, release `20261203-electric-seams-v1`,
seed 2026120202, shot zero, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The guide fixes possible endpoints. The clocks and ranges below are
**requirements**. [Sharp replies](../row_27/tree_reply.md) on its
contacts fail the straight-range test.

Work to first order about a flat static blank with uniform clock rates.
Set the light speed to one by calibration. Use
\(ds^2=N^2(-dt^2+g_{\rm opt})\) on this region. Light return times
give distances of the [optical metric](https://arxiv.org/abs/1101.4375)
on a reciprocal stationary path. The proper spatial metric is
\(N^2g_{\rm opt}\). Let n=δ log N relative to marker 2, whose rate
defines the time unit. At each setting the stations remain at rest.
Allow different first-order station displacements between settings.

For each directed pair subtract calibrated turn delays. On the sender's
own clock take the **square of half** the corrected round trip and then
its slope Eᵢⱼ with preparation. For blank squared length D,

    Eᵢⱼ = δDopt + 2D nᵢ,       nⱼ−nᵢ = (Eⱼᵢ−Eᵢⱼ)/(2D).

Use one direction of each of the 16 pairs plus the reverse on
21,23,2X,2Y,15,16. These 22 slopes determine all six relative rates
and all optical slopes. The tree used to derive rates cannot check
itself. Add 31 or another unused reverse direction and predict its
slope. No global history or external rate is required.

## The missed component

Take marker 2 as origin with dimensionless coordinates in the shared
slot convention and blank step r. The Gram G has diagonal 1 and
off-diagonal −1/√5. Approximate n by a linear form plus a homogeneous
quadratic Q. The ten markers all have coordinate sum ℓ=0 or −1.
Their clock design has rank nine including the constant. The invisible
perturbation ℓ(ℓ+1) has Λ=r²Δn=30+12√5. Keeping the optical metric
fixed leaves every endpoint and light reading unchanged. The [larger
extract](tip_gradient.md) has the same obstruction.

The direct 5Z convention would give a nonzero clock determinant
44+20√5. But then [YZ² is 2.105573](survey_marks.md), inconsistent
with assigning that enrolled contact unit length in the same ruler.
No choice of orientation is inferred from rank.

## Recover the missing term

Obtain Hᵢⱼ, the derivative of the **proper** squared distance on a
matched pair, by independent means. First variation along the blank
straight chord gives H=δDopt+2D mean(n). Endpoint motion is identical
in the two comparisons. Differentiation of the path itself makes no
additional first-order term at a stationary path. Integrating a quadratic
on the unit interval therefore gives

    Q(xⱼ−xᵢ) = 3[(Eᵢⱼ+Eⱼᵢ)/2 − Hᵢⱼ]/D.

Use this on **12 and 23**. Apply the weights `two_weights` to n at
1,3,5,6,X,Y followed by these two Q values to get Λ. [Lean](RadarClock.lean)
checks the identity coefficient by coefficient. The six endpoint rows
on three linear and six quadratic coefficients have rank six. Appending
the diagonal and off-diagonal trace rows gives rank eight. Their ratio
in the Laplacian is irrational, so any rational span containing the
Laplacian must contain both rows. One rational chord cannot suffice.
Of the 120 pairs of survey chords, 33 work.

With clocks at 4 and W too, one proper chord at 12 suffices. With
a separately established zero gradient at 2, relative clocks 1,5,6,X
alone determine Λ. Without using the tip values to infer Q, four
independent chord differences suffice. The minimum claims concern
these rational registered directions and the stated quadratic model.

## From the comparison to fixed proper volume

For a linearized spatial conformal change 2nI, the scalar variation
is div div(2nI)−Δ tr(2nI)=−4Δn. Let T sum the optical squared slopes
with the [motion-cancelling weights](survey_rank.md). Then

    δScal = −6T/(r⁴ det G) − 4Λ/r²,
    δA at fixed volume = 4πT/(5 det G) + 8πr²Λ/15.

The final equation uses the leading [small-ball formula, eq. 5](https://arxiv.org/pdf/1505.04753#page=2)
at proper volume 4πr³/3. Bound the differentiated remainders and all
calibration errors separately. For r=1 the worst-case gains on raw
squared slopes are below 834 for echoes and 286 for proper chords.
At unit positive sectional variation the supplied static de Sitter
control gives optical scalar −6 and physical scalar +6. The hidden
example and the moving flat control agree on every echo yet differ in
area slope by 95.2243. The examples test the inference only. A [phase
ruler](phase_area.md) would also require an independent physical cell
length. To test [gravity strength](codata_area.md), measure the same
source and entropy change and justify stationarity on that region.
