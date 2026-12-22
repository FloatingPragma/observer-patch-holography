# How much of a clock turn is left after the second contact?

Home 19 sends a phase around five contacts and reads it back on
its first active write. **Less than 0.000009 periods remain after
the second contact** if the travelling hand has at most one period
to spend and the pulses keep their calibrated directions. Allow a
little more total rotation or change the frame of the pulses and
very different timings fit the same signs.

[Plan](PLAN.md) · [Acquisition](runs.py) · [Receipts](receipts.json) ·
[Delivered records](returns.npz) · [Reader](inverse.py) ·
[Intervals](inverse.json) · [Checks](test_inverse.py) ·
[Finite implications](Clock.lean)

## 1 · A single return in the ordinary records

Trace each of 2,239 first-write signs on 384 ordinary L0 spheres
back through the recorded transfers in reverse appointment order.
Exactly one moving hand returns for a read at its own origin on
that write. On 202612434 the path is **19 → 5 → 15 → 10 → 14 → 19**,
across contacts 8, 21, 19, 17 and 28. The starting load is a single.
This identifies a phase tag up to its first read. It establishes
neither a persistent charge nor a particle.

The route was selected retrospectively. For each of four opening
phases at home 19, change only its returning detector's uniform
draw to bisect the threshold 22 times. Each trial runs [Unison
Relay](../../law.py) from opening to consent. The offers, appointments,
contact words, meters and other first signs match the ordinary trial
through this read. A later appointment can depend on the sign.
The 88 controlled settlements give 440 active writes. Opposite
service agrees, as do all twenty deliveries per sphere. These are
repeated settings of one preparation. Ordinary signs alone give
no such precision.

## 2a · What the four detector thresholds measure

Home 19 reads its own sign. Reconstructing the five contacts
uses the shared journal after consent. The local reference interval
at 19 is $\pi/(6\ln 3)$ per active
write. Measure rotation in units of the nominal free turn over
that interval. The apparatus supplies the [port axes, free rates
and detector](../../elapsed/INVERSE.md). At each contact use the
directed pulse from the recorded offer difference. The link equals
the pulse on this opening, so the combined gate is its square.
No simulator hand or link is an input to the reader.

Allow six nonnegative free durations $t_0,\ldots,t_5$ before,
between and after the five instantaneous gates. Require the same
durations for all phase probes. The first and third gates use
port 1 and commute with the free turn. Thus the reader uses

$$
x=(T,U,V,W)=(t_0+t_1,t_2+t_3,t_4,t_5).
$$

In particular it cannot tell which side of the first gate the
early rotation occurred on. For input phase $j\pi/2$, let $a,b$
be the two output amplitudes including the odd detector's factor
$-i$ in $b$. Then $p_j=|a+i^j b|^2/4$ and
$Z=\bar a b=(p_0-p_2)+i(p_3-p_1)$. Each bracket has width
$2^{-22}$. The inversion adds $10^{-9}$ at each end. All four
brackets enter the estimate.

| Quarter turns | Measured bracket, rounded outwards | All rotation before first gate | Equal time in six intervals |
|---|---|---:|---:|
| 0 | 0.280681848 to 0.280682087 | 0.280681880 | 0.245982988 |
| 1 | 0.136582374 to 0.136582613 | 0.136582378 | 0.119469625 |
| 2 | 0.192837953 to 0.192838192 | 0.192838080 | 0.233126562 |
| 3 | 0.336937427 to 0.336937666 | 0.336937582 | 0.359639924 |

### Covering every allocation of one period or less

Put $x_0=(1,0,0,0)$, $d=\partial_T Z(x_0)$ and
$q=(Z-Z(x_0))/d$. On the closed simplex $\sum x_i\le1$,
the 144-bit interval calculation gives

$$
\Re q\le -(1-T)/20,\qquad \Im q\ge-0.67 .
$$

Here is how to check the enclosure. Splitting each triplet turn
into its axial and transverse parts gives 16 terms
$c_k\exp(i f_k\cdot x)$ in $Z$, with frequency components
$(s-\rho)\pi/6$ for $s=0,1$ and $\rho=(3+\sqrt5)/2$.
Start with the origin and the four coordinate vectors. On each
simplex interpolate the two inequalities from their vertex values.
For each term, the scale of the interpolation error is at most
$|c_k/d|$ times half the phase variance under the barycentric
weights. This follows by Taylor expansion about the mean phase.
The variance is bounded by one quarter of the squared vertex
phase range.

At a simplex touching $x_0$ the first inequality is sharp.
Instead use the tangent at $x_0$ and bound the remainder by
$\sum_k |c_k/d|[f_k\cdot(x-x_0)]^2/2$. This quadratic is convex,
so checking the affine upper bounds plus that error at each vertex
suffices. Bisect the longest edge on any inconclusive simplex.
The calculation visits 6,587 simplices, with maximum depth 19.

The observed contrast gives $\Re q\ge-4.44816\times10^{-7}$.
Hence **$T\ge0.99999110368$**. The [Lean checks](Clock.lean)
take the numerical enclosures as premises. The interval computation
uses the recorded floating-point inputs and ideal calibrated
operations. The padding does not estimate uncertainty in the
apparatus calibration.

**Controls.** At total duration 1.02400406305, an allocation near
$(0.96546,0.02,0.01855,0.02)$ fits all four raw brackets. The
[full precision values](inverse.py) matter. A separate ambiguity
holds even at total one. Write $F(t)$ for the free turn and $r_j$
for the duration remaining after gate $G_j$. Replacing each gate
by $F(-r_j)G_jF(r_j)$ cancels the intervening turns exactly. Every
division of the same total then gives the original product with
the turn at the start. Both are mathematical checks on the proposed
reading. The executed law keeps the original gates.

## 2b · What this would mean for distance

Assume that the turn measures continuous proper time, that home 19
counts one wall period from opening to read, and that the static
lapse nowhere exceeds the wall value. Then at least $T$ wall
periods precede the second gate. At unit optical speed the total
optical length between contacts 21, 19, 17 and 28 is less than
0.000009 wall light periods. All five homes share corner 9.
Localization anywhere in their patches allows the contacts to
coincide. The record supplies no positive lower distance.

### Could a compact circle describe the phase?

This comparison is retrospective. Keep the local pulses fixed.
Use the [circle description](../../elapsed/CIRCLE.md) of the
crossing links alone. Summing the signed opening differences
divided by $6\sqrt{12}$ gives $A=0.451084095715$ radians to
twelve decimals. The same value follows from the five triplet
determinants with the specified lift.

The calibrated harmonic gap is five. For an alternative integer
gap $g$, rotate the measured contrast by $\exp(i(g-5)A)$ before
testing the inequalities for $q$. Within $|gA|<\pi$, gaps from
$-5$ through $4$ all fail. Gaps **$-6,5,6$** fit. The two
alternative allocations in the [results](inverse.json) fit all
four unpadded brackets. Adding the special unitary requirement
$3m+2n=0$ for integer indices with $g=m-n$ leaves only
$(m,n)=(2,-3)$. This restriction comes from the supplied
representation. The timing bound uses gap five.

For a radius test add the constant-radius term
$R^2(d\psi+\mathcal A)^2$ to the static metric. Require a
horizontal wall clock, five-dimensional proper time $\tau$ on
the travelling hand and a connection integral $A$ calibrated
relative to the stationary reference at 19. If the endpoint
returns to the same circle coordinate, vertical length is at
least $R\min_j |A+2\pi j|=R|A|$. The triangle inequality applied
to the increments of proper time and absolute vertical length
gives $\tau^2+(RA)^2\le1$. With $\tau\ge T$ this requires
**$R<0.009352$ wall light periods**. No electric arrival time
enters.

Home 19 has no independent observation of that endpoint on the
circle. With a free endpoint, $d\psi=-\mathcal A$ permits any
radius at zero vertical cost. An internal relative phase gives
the same sign predictions. The readings establish neither a
spatial extra dimension nor a gravitational field.

## Replay

From the repository root, read the archived deliveries with

~~~sh
p=model.candidate_laws.unison_relay.latency.loop
python -m "$p.inverse"
python -m pytest -q --noconftest -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency/loop
~~~

To repeat all 88 settlements and compare them with the archive,
run the following with the Large Defect Collider checkout alongside
this repository.

~~~sh
python -m "$p.runs" ../large-defect-collider
~~~
