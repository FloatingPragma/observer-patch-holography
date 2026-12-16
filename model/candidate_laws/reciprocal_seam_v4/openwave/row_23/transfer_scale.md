# Two beat frequencies on the same four holders

**2a · A and D can separate two prices from two delays.** Start a
mark at A and ask only if either end holds it. Four return rates per
preparation give two neutral reference frequencies and two charged
transfer strengths. Both give the same electric coefficient magnitude
1/108. A fifth rate checks the prediction. A separate phase calibration
recovers the sign.

[Rates](transfer_scale.json) · [Reconstruction](transfer_scale.py) ·
[Controls and precision](test_transfer_scale.py)

Use the [same contacts](charged_probe.md) with new stocks. These are
simulated follow-ups on the Level 202 r3000 chart, release
`20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
A, B, C, D are 1597177764, 1597177784, 1597177736, 1597177739.
Count matched continuing writes from release, including waits. One
period visits BC then AB and CD together. Hold exterior fluxes at zero
and park the faces. Use a fresh copy for each stop and keep every trial.

| Launch at A | Other stocks | BC, AB, CD in thirds | Measured gaps in radians per period | Predicted and replayed end rate at ten writes |
|---|---|---|---|---:|
| Neutral upper 4 | vacancies | 0, 0, 0 | 1.570796, 2.094395 | .500000 |
| Lower 5 | positive singles 1 | −2, −3, −1 | 1.577394, 1.999761 | .418899 |

## Four stops suffice even with unknown stationary delays

For reflection parity σ = ±1 use outer and inner combinations
O=(A+σD)/√2 and I=(B+σC)/√2, including matching electric records.
The launch and terminal question give equal weights to the two
uncoupled channels. For unitary periods with principal gap Θ and
one-period hop probability Y², the miss rate after n periods is

    fₙ = ½ Σ Y² sin²(nΘ/2) / sin²(Θ/2).

This follows by taking powers in each two-dimensional channel.
Put x=cos Θ with weight Y²/2. The total weight is f₁. The next
three cosine moments are (fₙ₊₁+fₙ₋₁)/2−fₙ for n=1,2,3, with f₀=0.
Convert cos(2Θ), cos(3Θ) to powers. If a,b,c,d are the moments of
1,x,x²,x³, the two roots satisfy

    (ac−b²)x² − (ad−bc)x + bd−c² = 0.

The determinant is positive for distinct visible gaps. The first
two moments give both weights. The sharp reader orders gaps by size.
Parity labels are checked separately below.

The [local comparison](../../SPEC.md#the-local-comparison) has electric
squares 14,6,6,14 in A to D order on the lower trial. Write g for exchange
and χ for price per square per write. Set D=4χ on charged copies and D=0
on neutral ones. Up to scalar phase each period is

    [[C−iZ, iY], [iY, C+iZ]] diag(exp(iθ),exp(−iθ)),
    w²=g²+D²,  C=cos w,  (Y,Z)=(g,D) sin(w)/w.

The BC visit contributes θ=(1−σ)g/2−D. The inversion allows arbitrary
stationary θ per channel. Neutral Y²=.5 gives g=π/4 on 0<g<π/2.
Carry this exchange calibration to charged trials. There Y²=.499761431
in each channel. Since sin(w)/w decreases on 0<w<π, each fixes |χ|
on this branch independently of θ. With absolute errors ≤10⁻⁸ per
sharp probability, the interval test gives 1/120 < |χ| < 1/98 in both.

**Three consecutive stops can miss a change.** The first three fix
total weight, mean m and variance v of x. Assign fractions t and 1−t
to m+√(v(1−t)/t) and m−√(vt/(1−t)). On charged copies t=.5001 instead
of .5 gives unequal prices and the same first three rates. Both hops
are attainable with |D|<.1 and Y²<(1−x)/2, so a choice of θ realizes
each gap. The fourth rate changes by more than 10⁻⁵. This minimum
concerns this sharp reader with independent unknown diagonal delays.

## Sign and held change

On separate copies supply the phased inputs (O+I)/√2, (O+iI)/√2, O.
At one and two periods form rows a,b of twice the three end rates minus
one. For the Bloch rotation R these are Rᵀe and (Rᵀ)²e, with e the
outer pole. Dotting Re with e, a and e×a gives a_z, b_z and (a×b)_z.
Thus its transverse component is

    V = [b_z−a_z² + i(a×b)_z] / (a_x−i a_y) = 2iY(C+iZ).

Recover positive Y from Y²=(1−a_z)/2, then w=acos C, g and signed
χ from Y and Z. The ratio (a_x+i a_y)/conj(V) gives exp(2iθ).
This independently checks the common exchange. The angle between
e−a and a−b is Θ and their cross product gives the mode axis.

With ±10⁻⁵ per calibrated probability both charged prices lie in
(.00924,.00928), consistent with [the separate count](../row_26/star_price.md).
Use only the even neutral half-gap for g and the even charged price.
The registered BC phase then predicts an odd O end rate at **six
writes** in (.9857,.9860). Direct replay gives .985871. A 25% higher
odd price with the corresponding BC phase predicts (.9778,.9782).
These are design error bounds around simulated probabilities.

The charged probability of switching between the two measured neutral
modes in one period is sin²(Θ/2) times the squared sine between the
neutral and charged axes. It is .004222 and .001932. A supplied whole
BC exchange before release leaves the even launch alone but changes
the odd transfer to .680658. The odd first input's end rate moves from
.996331 to .003669. This is a launch change at the same coupling.
The tests also check the mode formula with a supplied coherent terminal
projection. Only end positions enter the inversions.

**OW-23 scope.** The frequency standards are neutral standing waves
on the same path. Their identification across preparations assumes
the registered reflection, clock and stock correspondence. The sign
test additionally requires a calibrated phase convention. These are
finite principal beat gaps, with no absolute energy origin or measured
reservoir recoil. A change of waiting phase can move the gaps at fixed
price. There is no observed running here or onset prediction from
a lightest freely propagating charge.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.transfer_scale`
from the repository root.
