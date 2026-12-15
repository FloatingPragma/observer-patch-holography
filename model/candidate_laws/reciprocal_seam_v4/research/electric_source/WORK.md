# How do the observers separate creation, activation and switch work?

## One reversible source

A and B each have one outer link oriented from home to tip. Two more
links connect their homes via a relay and point from A to B. Let the
four starting fields be (a,x,y,b). If the left charge in thirds is q
and the right charge is −q, the two tip indicators l and r give

    (a−lq, x+q, y+q, b+rq).

The opposite ends read the negatives. Subtracting the outward sum from
each holder's charge gives the original five exterior readings. The
middle two squares change by 2q(x+y+q). Demand a nonzero write and
no change to their sum. Thus q = −x−y. On (1,2) only the lower at A
can be created, with its conjugate at B. On (−1,−2) the signs reverse.
The same rule admits three colours at (0,−1). With no admissible write
the blank stays blank. This restriction is part of the apparatus.

C's battery has two links. A colour of charge one in thirds moves
across both on conversion and returns on the inverse. The fields change
from (u,v) to (u−1,v−1). C prices the drop as B = nz, with
n = 2(u+v−1) and z the phase price of one squared field unit.
A negative B means the battery absorbs work. The initial setting
prepares those fields. Its cost is external to the exposure.

The [operator](source.py) keeps the blank and all forty pair words.
The ten branches of the earlier converter retain their amplitudes
on allowed writes. Each has a real matrix element g/√10 to the blank
at the two homes, with g the v4 exchange coefficient. No rescaling
follows selection. The adjoint restores both the blank and the battery.
The active outer links have generator g(I−X) plus the electric price
on **every** link. For the conjugate branch use the opposite charge
in the field write. On a parked contact only the electric price remains.
The signed labels, simultaneous battery move and coherent converter
are supplied operations. No derivation from ordinary v4 swaps is assumed.

## What C can infer without using the generator

Subtract the price of the unused fields and the discharged battery.
The input is a blank with energy B. Write s for the surviving blank
amplitude and u and v for the amplitudes of an emitted pair with the
active stock at home and at its tip. Its partner stays home. The
[detectors](banks.py) on fresh trials have three outcomes each.

| Bank | First two probabilities | Third probability |
| --- | --- | --- |
| Occupation | H = abs(u)² and T = abs(v)² | 1−H−T |
| Source signs | abs(s±u)²/2 | T |
| Position signs | abs(u±v)²/2 | 1−H−T |
| Quarter turn | abs(u±iv)²/2 | 1−H−T |

C's sign comparison recombines the battery, connector and pair records.
A copied discharge record destroys that comparison. Let S, X, Y be
the first probability minus the second for the last three rows.
Let the emitted sector have Hermitian response with diagonal A,D and
upper right entry C+iJ. The only coupling from the blank is the real
home amplitude k. Conservation during a fixed exposure gives

    AH + DT + CX + JY = B(H+T) − kS.

On connection the expected coupling is zero. On disconnection the
switch changes the mean by −kS. Dropping this term fails the direct
work check. This balance stops before the terminal measurement.
It neither implements the controller nor prices its subsequent reset.

For both ends parked, T vanishes. Two trials (n,count) = (−54,3)
and (54,3) determine the common pair price and k. For each single
active end, (0,6), (0,8), (108,4) and (162,9) determine A,D,C,J.
The exposure settings were chosen for numerical conditioning on the
simulator. Only the two-ended trials serve as held-out forecasts.
The [reader](read.py) uses the independent [colour calibration](../opposed_tips/prediction.py)
divided by nine for z. It removes the fitted parked price once from
the active response. The smaller eigenvalue gives the lowest work
above parking on this two-position domain. The test for an added
cost changes both signed stocks by the same amount. A term proportional
to charge contributes zero to every word even with both ends active.

## Uncertainty and joint prediction

Each of 136 banks has 2²⁹ simulated trials drawn as one multinomial.
Seeds 947 and 967 cover the base and added-cost experiments. For the
408 marginal probabilities in each experiment use a simultaneous
Hoeffding radius ε = √(log(816/.01)/(2N)) + 10⁻¹⁰. A sign has radius
2ε. Bound H+T by the blank frequency. For each product of a calibrated
coefficient and a bounded reading, allow the full coefficient error
plus the absolute fitted coefficient times the reading error.

For a measured system Lx = b with componentwise allowances dL, db,
put R equal to the numerical inverse and x₀ = Rb. A bound on the true
solution's absolute error e satisfies e ≤ c+Fe with

    F = abs(I−RL) + abs(R)dL,
    c = abs(R)(abs(b−Lx₀)+db+dL abs(x₀)).

The reader checks the maximum row sum of F is below one and checks a
supersolution after adding numerical margins. Iteration then bounds e.
The norm of the matrix of entry radii bounds the eigenvalue error.
These are statistical bounds with stated numerical allowances. The
floating point operations have no directed-rounding certificate.

For both ends live, the [forecast](predict.py) adds the two inferred
responses on the tensor product and removes one duplicate parked price.
The battery, coupling and position terms give an operator error bounded
by the coupling radius plus the larger of the battery and joint block
bounds. Integrating the difference between the two unitaries bounds any
outcome error by the exposure count times that norm. The six settings
combine with two connector orientations and four field pairs.

The [joint replay](joint.py) uses seed 953 and two million trials per
setting. Its six bins include the blank, four terminal words and all
other outcomes together. A .01 simultaneous error budget covers all
288 frequencies. The added two-tip interaction is a calculated control.
The base banks, colour calibration and joint trials together have at
least 97% simultaneous coverage under the stated assumptions, or 96%
including the added-cost banks. The count budgets describe synthetic
draws. They imply no laboratory resolution or clock stability.
