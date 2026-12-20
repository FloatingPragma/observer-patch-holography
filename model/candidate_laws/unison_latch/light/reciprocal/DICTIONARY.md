# Two descriptions of the same measurements

**2a and 2b.** The [radial return](RETURN.md) gives a possible
three-dimensional interior for the measured contacts and phase.
A compatible two-dimensional description can be useful too.
[Calculation](surface.py) · [Results](surface.json)

## Use the same travel times

Give the surface sites the same directions, clock units and visits.
If their angular separation is $\theta$ and $z=\sqrt{1-\beta^2}/\beta$,
assign the nonlocal delay

$$
 D(\theta)=\frac{2R}{z}\operatorname{asinh}(z\sin(\theta/2)).
$$

Substitute $HR=\sqrt{1-\beta^2}$ in the static patch travel time.
The two expressions coincide. Computing one from angles and the other
from three-dimensional chords gives a largest difference below
$2\times10^{-16}$ periods over the 200 home and contact sites.
On the screen use one local operation with the free turn $U(T)$
and the same wait until relay. Retain the port, link and pair
operations, measured exchanges, storage, loop response and detection
rule. Every schedule constraint and predicted probability of that
description is unchanged. The delay and turn are supplied on the
screen. This equivalence concerns the tested protocols and makes
no assertion of a general field duality.

## Require travel along surface arcs

As another control replace the fast delay by $R\theta$. Take the
native hand tick as an update at the start of the write. Allow
0.058864 periods for previous neighbour readings to arrive before the
first contacts. With the same slow loop channel and waiting allowed,
**all 7,663** archived visit lists fit in one period. The longest
total takes 0.936470 periods rounded up. Charging the full radial
return interval before the first relay instead leaves 7,661 fits.
This control distinguishes two timing budgets. The intrinsic tick
does not explain the proper duration of a freely travelling clock.
