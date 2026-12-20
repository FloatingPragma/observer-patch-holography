# When does the same causal order need less volume?

**Keep the causal comparisons. Measure how much fits within the same
proper radius.** In OPH's small-ball argument, an interior entropy
gain $s$ at fixed volume predicts a volume deficit at fixed radius
$\ell$,

$$
 \delta V|_\ell=-\frac{\ell}{3\eta}\,s+o(\ell^5),
$$

when the first-order balance holds to $o(\ell^4)$ and the same smooth
geometry supplies both surveys. The entropy change here is of order
$\ell^4$. This is a prediction for an observer who can independently
measure the source, the radius and the content of the ball.

[Finite error proof](Volume.lean) · [Two-radius reader](Centre.lean) ·
[Spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2359) ·
[Measurements on Latch](../aperture/README.md)

## Which space is left on the screen?

A ball and its exterior can share a finite set of distinguishable
reports. With $d_i$ possible exterior answers given interior answer
$i$, the shared budget is

$$
 H(p)+K(p)=\log\sum_i d_i-D_{\rm KL}\left(p\,\middle\|\,d/\sum_i d_i\right),
 \qquad K(p)=\sum_i p_i\log d_i .
$$

The [four-home test](../stock/README.md) reaches the ceiling in the
ideal fair law on one alphabet. At a full reference the derivative
vanishes along every differentiable two-sided variation with a common
ceiling. The area step identifies the change of $K$ with $\eta$ times
the change in independently surveyed area at fixed proper volume.
Equivalently, establish a tight bound $S+\eta A\le C(V)$ on those
physical preparations. The [finite theorem](../../unison/proofs/common/settled/relay/Capacity.lean)
then supplies stationarity. A detector can close the premise even
when it cannot resolve the final gravitational effect.

This distinction fixes the sign. The familiar inequality
$S_{\rm inside}\le\eta A$ on its own allows spare capacity.
At a smooth point of equality along a two-sided path it would give
$\dot S=\eta\dot A$. OPH's shared budget instead gives
$\dot S=-\eta\dot A$. Imposing both equalities on the same nonzero
transfer is inconsistent. The missing identification is which
exterior distinctions the observed area measures.

For finite errors let $a$ be the signed area change at equal volume,
$v$ the signed volume change at equal radius, $e$ the budget error in
nats and $b$ the geometric error in volume. The [small-ball lemma](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2535)
relates the two comparisons. The [Lean proof](Volume.lean) gives

$$
 s+\eta a\le e,\quad 3v-\ell a\le3b
 \quad\Longrightarrow\quad
 3\eta v\le\ell(e-s)+3\eta b .
$$

An entropy gain $s>e+3\eta b/\ell$ forces $v<0$. A full reference
with bounded slack and a ceiling on the perturbed reading suffice for
this sign. No saturation of the perturbed preparation is required.
For several matched shells use the independent
[radius comparison](../../../../Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean).

## 2b · One order, two volumes and a clock that can tell

Here is a local calculation. It is independent of the simulations.
In units $c=1$, compare flat spacetime with

$$
 ds^2=\frac{-dt^2+dr^2+r^2 d\Omega^2}{(1+k r^2/4)^2},\qquad k>0.
$$

The conformal factor is positive and equals one at the centre.
All causal relations and the clock on the central line agree.
Static radial light signals still take coordinate time $r$.
Nevertheless the spatial proper radius is
$\ell=2\arctan(\sqrt{k}\,r/2)/\sqrt{k}$ and the areal radius is
$\sin(\sqrt{k}\ell)/\sqrt{k}$. Thus

$$
 V_k(\ell)=4\pi\int_0^\ell \frac{\sin^2(\sqrt{k}\,x)}{k}\,dx
 =\frac{4\pi\ell^3}{3}\left(1-\frac{k\ell^2}{5}+O(k^2\ell^4)\right).
$$

It is smaller than the flat volume at the same proper radius.
For a sphere of the same volume as a flat ball of radius $\ell$,
the area difference is $-4\pi k\ell^4/5+O(k^2\ell^6)$.
This verifies the factor $\ell/3$ to leading order.

An immediate echo returns to the centre in time $T=2r$. An
independently calibrated stationary clock there sends pulses with
frequency ratio $f=1/(1+kT^2/16)$ relative to the centre.
So one comparison gives $k=16(f^{-1}-1)/T^2$. Reserve a different
echo distance to test the same $k$. Equal light cones alone cannot
supply that ratio. Conversely, fixing the continuum order **and**
proper clocks through every event under the
[metric uniqueness hypotheses](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L832)
removes this freedom. Fixed event weights can fix the four-volume
of a given set. A spatial ball selected by proper radius may include
different events. A spatial three-volume and a spacetime four-volume
are different measurements. See also [Surya on causal sets](https://link.springer.com/article/10.1007/s41114-019-0023-1).

This example isolates spatial contraction. Its lapse decreases
outwards, so a freely released body initially at rest away from the
centre accelerates outwards in these coordinates. Spatial contraction
alone does not establish the observed sign of gravitational attraction.

## 2a · Which part of the Einstein tensor can be read at finite radius?

The [central theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2942)
does more than give the sign. It proves the full tensor equation at
the central event of the stipulated common reconstruction, at every
admitted drive with its stated source units and limiting reference
rate. At finite reference rate the paper gives the rate correction.
Here is a way to test the angular and clock premises without passing
the source strength into the reader.

In one filter frame take three orthogonal survey axes. Along one
axis take $y=r e_j$, $0<r<1$, $s_r=\sqrt{1-r^2}$.
This $r$ is the paper's dimensionless survey coordinate.
Use either the angular mark probability $Q$ or the separate
clock rate $\nu$ giving $Q=2\nu^2/s_r^2$. For each instrument form

$$
 C_j(r)=\frac{4(1/2-Q)}{s_r r^2}.
$$

Under the paper's equation for the opening, set $D=E b_j^2$.
Then $C_j(r)=g/(1+x)$, $g=zD/7$ and $x=(D r^2/14)^2$.
Consequently **two radii suffice**. For $A=C_j(r)$ and
$B=C_j(r/2)$ the [exact identities](Centre.lean) are

$$
 g=\frac{15AB}{16A-B},\qquad C_j(r/4)=\frac{16AB}{17A-B}.
$$

A true zero gives zero at all three settings. A noisy interval
containing a zero denominator never licenses division. When
$0\le x\le X$ and the error on $A$ is at most $e$, use
$|g|\le(|A|+e)(1+X)$ instead. For well separated denominators
propagate the full interval, including the calibration of $r$.
There is a third test of the profile because $x$ and $g$ must also
give the same $D$ at the independent reference rate.

Adding the three $g$ values gives $zE|b|^2/7$, the central
normal contraction in the unit chart. The forward proof identifies
that number with the geometric response. The inverse uses neither
$E$ nor the source polarization. Check the third radius, an
independent source journal, a blank control and a held orientation.
In ten independent frames compare both reconstructions of the
tensor using the [finite bounds](../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175).
A successful scalar reading in one frame can test the first link.

**Resolution matters.** At the paper's $\epsilon=1/36$, attenuation
$7/128$, $z=4/(3\pi)$ and $b_j^2=1$, the predicted absolute deviations
from half at 0.8, 0.4 and 0.2 are about $4.84\times10^{-7}$,
$1.85\times10^{-7}$ and $4.94\times10^{-8}$. Even a sampler
permitting controlled bisection would miss them with the 18-bit
spacing used for the [other clock test](README.md). A raw fresh
odd-split coin is exactly fair given its inputs before the offers.
Calling that coin the opening would give $A=B=0$ at every setting.
A conditional comparison of later records must carry the response.

## Which evidence belongs to this argument?

* The [original ten-filter follow-up](https://github.com/FloatingPragma/observer-patch-holography/blob/07386038fef23ec1d0f2edab1aabe7bcce0f5d48/model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/raytensor/coincidence/CENTRE.md)
  predicts the held normal at $1.37018\pm0.09363$ and reads
  $1.37210\pm0.02312$ through angles and $1.37080\pm0.07706$ through
  clocks. It uses a prepared follow-up on the retired v5 registration
  and a supplied survey. It did not run the present Latch experiment.
* The [Spindle survey](../../unison_spindle/LABELLED_RULER.md)
  tests central statistical curvature against relative entropy.
  The [paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3045)
  distinguishes this part of the argument from ten independent
  physical frame readings.
* The [Latch gate](../aperture/README.md) establishes a finite
  information budget on the selected reports. The two hands and
  [field ruler](RULER.md) admit different [interiors](INTERIOR.md).
  The clock in the opening formula, the independently surveyed
  proper area and the matched stress have yet to be identified here.
* The [surface reconstruction](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1326)
  recovers the ball's field algebra for its specified pair of
  conformal readings. Its [AdS version](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1381)
  uses two free fields with complementary boundary conditions.
  This supplies a precise reconstruction target. Identifying the
  pair in native Latch reports is a separate experiment.
  [Lashkari and colleagues](https://arxiv.org/abs/1308.3716)
  obtain linearized gravity around AdS with a holographic area
  and stress correspondence. [Jacobson](https://arxiv.org/abs/1505.04753)
  uses small-ball entanglement equilibrium. Both make the physical
  identification of the record at the boundary consequential.
