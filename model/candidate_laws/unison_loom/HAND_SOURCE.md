# Can a carried hand distinguish two energies with identical field reports?

**2a · Yes, when their derivatives turn the link differently.**
On four 320-home Unison Loom spheres, 5,272 signs constrain the
coefficient of longitudinal electric drift to **0.307–0.396**.
The field setting \(1/3\) lies inside. An additional local cost
per vacancy or double has a separate bound. Zero local cost fits.
The loop and electric instruments alone have exactly the same
predictions throughout this comparison.

**1 · What goes back into the field?** The [reverse test](HAND_RECOIL.md)
uses all the active electric reports on a selection of independent
homes. It limits a proposed extra impulse from carrying the two
blocks of the hand. A rule that sends a charge around either
adjacent ring to keep the net charge fixed changes the sign law.
The recorded signs reject the whole family of mixtures tested below.

[Energy comparison](cut_phase.py) · [Centre of the group](hand_centre.py)
· [Direct matrix tests](test_cut_phase.py) · [Finite algebra](HandSource.lean)
· [Carried signs](FLIGHT_HAND.md) · [Two clock measurements](CHARGE_CLOCK.md)

## Which readings enter?

Take the [eight original Loom settlements](manifest.json).
The LF manifest SHA-256 is
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Homes 0 and 319 compare the same active L2 reports after
delivery. The L1 calibration, from homes 0 and 79, is
[0.525344 radians per write](clock_fit.json). Use that
rate for the reference forecast only. Keep the two endpoint
copies of each contact for verification and count the event
once. A local write covers three ordered appointments. No
elapsed time is assigned to a delivery or scheduler.

Use the [checked numerical window](READER.md) through write
24. Disclose the appointment lists, preparation, opening
differences and the two ends' transactions. Withhold sign
outcomes until scoring. No closing meter, opening average,
measured loop height, stored matrix or random seed supplies
a predictor. Use the fixed ports, hand reset, transport,
analyser and force in the [law](law.py). The comparisons
change the indicated response on those records. They are
calculations on conditional alternatives. No new settlement
or selection by a physical sky position enters.

## Two contributions that a loop cannot separate

Use the [action](ACTION.md) convention. A seam points from
the lower to the higher home. D has entries +1 and −1 there.
The lower gain is f. After write t the relative charge is
\(q_t=\ell_t-\ell_0\) and the excess is \(a_t=\ell_t-1\).
The central electric signal e after the kick obeys
\(D e_t=q_t=\sum_{s\le t}Df_s\).
Write \(G=(DD^T)^+\) on zero sums and
\(P=D^TGD\). Grounding one potential gives the same differences.
P is the orthogonal projector onto gradients. The longitudinal
kinetic cost for the least field with this charge is
\(q^TGq/12\), as in the [work measurement](TRACK_WORK.md).

**Change the kinetic generator of the drift.** Hold the
ordinary kick fixed. In the central part of the generator
integrated over one write, replace \(\|e\|^2/36\) by
\[
  \frac{\|(I-P)e\|^2}{36}
  +\frac{d}{12}\|Pe\|^2
  +m\|\ell_0-1+D e\|^2 .
\]
On a recorded charge this last term is m per vacancy or double.
Here m is an action coefficient per write. It has no conversion
to mass. The trial uses a specific extension away from the
charge constraint. The metric gives conjugate momentum \(e/6\)
for a central link angle. Taking six times the derivative
therefore adds the following angle to the ordinary turn,
\[
  D^Tu_t,\qquad
  u_t=(d-1/3)Gq_t+12m a_t .
\]
The term in m is local to the two endpoints. The projection
in d uses the whole matched charge. The native settings
are \(d=1/3,\ m=0\).

**Exact field tie.** Multiplication of each link by
\(\exp[Y(D^T u)_s]\), with \(Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)\),
changes no closed product. The factors are central and
their exponents telescope. This applies to every cyclic
starting point of each ring, so its contribution to the
next force is unchanged. With the same transfer records
the electric reports stay identical. Loads and the stop are
independent of hand outcomes. Induction proves equality of
the loop, electric and load laws, including their active
durations. Hand signs and commitments containing those signs
can differ. The comparison keeps the temporal frames and
apparatus fixed. A simultaneous redefinition of all frames
would also transform those instruments.

**What the hand retains.** Use the [sign formula](CLOCK_FIT.md).
On a firing write t let i be the hand's origin and j its
measured destination. The extra angles on any number of
crossings telescope to the difference of the accumulated
potentials at i and j. A crossing always triggers a final
read and reset. There is no previous silent crossing.
If the hand has aged r writes and its ordinary coefficients
are A and B, its new probability is
\[
 p(+)=A+\Re\{B\exp[-i(r\theta+(d-1/3)L+10mN)]\},
\]
\[
 L=\tfrac56\sum_{s<t}[(Gq_s)_i-(Gq_s)_j],\qquad
 N=\sum_{s<t}[(a_s)_i-(a_s)_j].
\]
The block weight difference is \(5/6\). The sum stops
**before** the firing write's own kick. Both extra columns
come solely from recorded loads. In particular N is integer.
Adding \(\pi/5\) to m is invisible to every sign.
[Tests](test_cut_phase.py) advance the changed five by five
matrices and compare probabilities, fields and ring products
with the formula through the numerical window.

## Measuring both terms

Let the common detector rate \(\theta\) vary over one full
turn. Allow \(-1\le d\le1\) including reversal and a full
branch \(-\pi\le10m\le\pi\). Compare all hands with the
[surviving charges](CHARGE_CLOCK.md) alone. A surviving
charge can change holders several times. No free flight
assumption is needed.

| L2 signs | Count | N = 0 | d with m fixed at zero | d with m free | m with d free |
|---|---:|---:|---:|---:|---:|
| All | 5,272 | 1,743 | 0.308–0.399 | 0.307–0.396 | −0.0082 to 0.0115 |
| Surviving | 1,908 | 476 | 0.300–0.415 | 0.298–0.414 | −0.0099 to 0.0148 |
| All without 6093 | 3,919 | 1,321 | 0.300–0.395 | 0.301–0.395 | −0.0082 to 0.0131 |
| Surviving without 6093 | 1,426 | 372 | 0.296–0.418 | 0.290–0.421 | −0.0099 to 0.0180 |

These are outer ranges. For m free intersect the full
comparison with a separate calibration on N = 0, where
m drops out exactly. This and different box widths explain
why a free range can be slightly narrower. The full common
clock range there is 0.492–0.560 radians per write. The
[product test](PRODUCT.md) measures the force and the
circulation turn. It has no sensitivity to d in this
extension. The two measurements allow the same turn.
Neither supplies a proper duration.

**Control with identical energy values.** Use
\(m\|\ell_t-1\|^2\) directly with recorded loads held
fixed in the variation. This agrees on every recorded
configuration and contributes zero derivative. Any price
then gives the same readings. Thus the bound above is on
a particular voltage response to an excess. The value
of a silent rest term remains unrestricted.

## Can a return path keep all the charge cuts fixed?

Use the **714** forward signs at distance at least two in
the [distributed comparison](FLIGHT_HAND.md). Also take
its 625 returning signs. Use the actual disclosed settings
for each history here, without the hidden-word average.
Check one crossing per selected hand. A returning hand
can have experienced a strict loss earlier in that write.
Keep the selection by trajectory and contact order.

Hold the opening link, traceless transports and all direct
pulses fixed. On the real lift accumulated since initialization
let \(\Theta_t=\sum_{s<t}e_s/3\), predicted by the calibrated
decoder. On the selected crossing replace just this central
angle. Compare reversal, no subsequent central drift, its
orthogonal projection \((I-P)\Theta\), and two local routes.

For seam j let \(c_1,c_2\) be the signed boundary vectors
of the incident rings, each oriented to start forward along
j and ordered by corner number. Use the angle
\[
 [(1-u)c_1+u c_2]^T\Theta,\qquad 0\le u\le1 .
\]
This covers one common split between the return paths
around the two adjacent rings. The derivative of either
loop sum gives zero net current at every home. The
orthogonal projection is the closest circulation to a
unit seam current in squared norm. These controls test
the forward hand response of the proposed couplings on
the same field drive. A changed dynamical field would
need its own comparison.

| Sign selection | No drift | Reversed | Projected | Both paths, u free |
|---|---:|---:|---:|---:|
| Forward | 78.59 | 127.49 | 58.42 | 94.07 |
| Returning | 39.64 | 86.57 | 24.09 | 43.27 |
| Forward without 6093 | 73.55 | 100.24 | 46.85 | 79.96 |
| Returning without 6093 | 30.74 | 51.03 | 21.98 | 25.13 |

Each entry is a lower bound in nats on the reference gain
over the best alternative, giving it a free common hand rate.
All exceed 6.908. The measured sensitivity does not require
an interpretation of the sky positions as a trajectory.
It does depend on keeping the other responses calibrated.

**An exact remaining tie.** Let
\(b_t=\frac13\sum_{s<t}\sum_{j\le s}f_j\)
on each seam. Gauss balance gives \(D\Theta_t=Db_t\).
The alternative angle
\[
 F(\Theta,b)=(I-P)\Theta+Pb
\]
therefore gives **every original sign probability** on
the same drive, including on paths with several crossings.
Its derivative in the field alone at fixed transfers is
\(I-P\), so any impulse paired with this derivative has
zero divergence. Among linear maps \(A\Theta+(I-A)b\)
that preserve every pair with the same divergence and
satisfy \(DA^T=0\), this A is unique. Equality on such
pairs fixes A on the kernel of D and the second condition
kills the orthogonal complement. This construction needs
a whole-sphere projection or an implementation of the
equivalent constraint. A variation in b is still a source.
The construction gives no local reciprocal dynamics or
payment rule by itself. It shows why the failure of the
two short returns cannot exclude every compensation.

## Continuous bounds

Condition on opening differences and the transactions they
produce. They also determine the stop and selection. The
sign draws are independent given this design with the named
resets and calibrated responses. If Q is the reference
forecast of a sign string and L its probability under a
tested parameter, the expected Q/L is at most one at that
parameter. Keep log likelihoods within \(\log 1000\) of
the reference or better. The same argument applies to
densities in the [electric comparison](HAND_RECOIL.md).
A union bound at 0.001 covers 32 sign controls (four
alternatives, four selections, two sets of histories),
12 energy comparisons (fixed, N = 0 and free on each
of four panels) and six electric comparisons. This gives
nominal family coverage of at least 95% for the listed
tests. The archive has been explored. No allowance covers
all retrospective questions or errors in calibration.

For the energy comparison write the probability of the
actual sign as \(p_i=A_i+\Re(B_i e^{-ix_i})\) with the
appropriate complement for minus. In a parameter box
of half-widths w the phase changes by at most
\(r_i=\sum_j |X_{ij}|w_j\) with columns r (age), L and N.
Use the [log tangent bound](CHARGE_CLOCK.md) at
\(s_i=\max(0.001,p_i)\). The linear term is bounded by
\(\sum_j w_j|\sum_i X_{ij}p_i'/s_i|\) and the quadratic
term by \(\sum_i |B_i|r_i^2/(2s_i)\). Also cap each
probability by \(\min(1,p_i+|B_i|r_i)\) and take the
smaller total log upper bound. The [search](cut_phase.py)
splits retained boxes and reports coordinate ranges.
A box wholly inside already witnessed extrema cannot
extend them. For the [one-crossing controls](hand_centre.py)
use the probability cap with 256 angular bins and 64
bins for the path fraction. Allow \(10^{-8}\) nats in
the floating-point bounds.

## 2b · Physical interpretation

The observations resolve a component of link transport
whose size depends on the charge history. Ordinary
singles also read it. They do not establish free motion,
an independent proper clock, a persistent species or
an electron rest energy. The [flight test](FLIGHT.md)
limits one identification with a free trajectory. Loom
is a candidate. The final law remains open.

~~~sh
python -B -m model.candidate_laws.unison_loom.cut_phase
python -B -m model.candidate_laws.unison_loom.hand_centre
python -B -m pytest -q model/candidate_laws/unison_loom/test_cut_phase.py
~~~
