# Can electrical uncertainty conceal a slower moving clock?

**On L3-1563001 a particular uniform half-light-speed interpretation
fails even with an unknown common electric gain. The eight L2
starts allow that interpretation.** Both allow unit rate and unit
gain. These are limits on two coefficients in a conditional detector
model. A separate speed or gravitational shift has yet to be measured.

[Follow-up plan](RATE_PLAN.md) · [Measurements](PHASE.md) ·
[Calculation](rate.py) · [Results](rate.json) ·
[Matrix check](test_rate.py) · [Guided comparison](../turnaround/RATES.md)

## 2a · What is observable?

Use exactly the 127 and 217 signs of the electrical comparison, first
22 active writes with increment $\pi/(6\log3)$ at the origins and
measurements received by home 0 at seal. In each panel use one gain
$g$ for both the longitudinal meter and its effect on every crossing.
The earlier test used per-start meter gains to forecast signs. Here
we use a **joint** likelihood, after inspecting those results. No
additional read occurs. Keep all transverse response, transfers,
orientations, pulses and contact appointments. Keep the free turn
at unit scale except in writes with one or more live moves before
cancellation. Give each of those a common multiplier $0\le s\le 2$.

The central electric rotation gives the **same** phase to every
triplet direction. The free turn leaves one triplet direction fixed
and rotates the other two. This difference alone does not guarantee
that a binary read distinguishes the two. Compute the actual sign
probabilities. With $m$ moving writes and $\omega=\pi/6$ the
positive amplitude, up to common phase, is

$$
 A(s,g)=e^{i(g-1)\Phi}\sum_{k=0}^m a_k e^{-ik\omega s}
                + b\,e^{-im\omega\beta s},\qquad
 \beta=(3+\sqrt5)/2 .
$$

Here $\Phi$ is the full [longitudinal phase](PHASE.md) at unit gain.
Compute $a_k$ by retaining powers of the triplet turn at each moving
write, then apply the measured pulses, link crossings and detector.
The doublet's free turn is scalar. Every neutral crossing after
cancellation affects $\Phi$ but cannot by itself select a moving write.

A useful check on the spatial reading is to write the single-write
phase as a difference of home potentials. Within one write it
telescopes to the potential at the initial home minus that at the
final home, independent of how many swaps intervene. A loop within
that write gives zero. [Tests on the earlier measurements](test_loop.py)
check these identities, the link forces and the consequences of
reversing one edge or dropping neutral crossings. This phase can
equivalently be accounted for with changes of local phases and
endpoint conventions. Alone it does not determine path length.

## 2a · Joint uncertainty

The conditional model specifies Gaussian errors on opening averages
independent of the sign draws, given trajectories and opening
contrasts. Pool the [projected meter estimates](PHASE.md) using their
precisions to obtain $\hat g$ with error $\sigma$. Let $p_i(s,g)$ be
the probability of the recorded answer at each actual detector.
For $\epsilon=10^{-7}$ the padded log ratio is

$$
 R(s,g)=\sum_i\log\frac{p_i(1,1)-\epsilon}{p_i(s,g)+\epsilon}
 +\frac{(g-\hat g)^2-(1-\hat g)^2}{2\sigma^2}.
$$

Compare with $\log(200)$. At a fixed true pair the probability of
exclusion is at most $1/200$ under this joint model and numerical
tolerance. This follows by integrating the reference likelihood over
the rival and applying Markov's inequality. The analysis is
retrospective. It does not control the choice among earlier studies.

First bound every denominator by $1+\epsilon$. The Gaussian term
then confines every surviving gain on the whole real line to within
0.490 of the L3 estimate or 0.460 of the L2 estimate. Both intervals
lie inside $[0,2]$. On that square use the [box calculation](../turnaround/RATES.md)
with the exact minimum of the Gaussian term across each box. For
direction components of magnitude at most one the first derivative
of the amplitude after centring its generators has norm bounded by
$D=(m\omega\beta+|\Phi|)/2$ and the second by $D^2$. Consequently
the probability has second derivative at most $4D^2$ in absolute
value. The log tangent and quadratic remainder bound every intervening
point. The scan retains possible aliases and rounds the outer bounds
outward. This is a numerical enclosure with the stated margin.

| Panel | Meter alone, one error | Joint gain bound | Joint moving rate bound | Moving rate with gain fixed to 1 |
|---|---:|---:|---:|---:|
| L3 | 0.9744 ± 0.0473 | 0.8349 to 1.1446 | 0.9326 to 1.0977 | 0.9326 to 1.0958 |
| L2 | 1.0360 ± 0.0338 | 0.9033 to 1.1631 | 0.8388 to 1.0616 | 0.8447 to 1.0538 |

Each entry is a projection. No statement that every point in a box
fits follows. At $s=\sqrt{3}/2$ and $g=1$, the log ratios are 20.712
and 2.791. The joint lower bound on L3 excludes that value of $s$
at **every** gain. On L2 the unit gain supplies a surviving example.

## 2b · What would this mean for motion?

If the free turn counts proper time, a moving write spans one unit
of inertial coordinate time, and a common uniform speed applies, then
$v/c=\sqrt{1-s^2}$. In this model L3 gives $v/c\le0.361$ and L2
gives $v/c\le0.545$. For varying velocity with the same per-write
proper duration these are bounds on displacement per write in
light units, by concavity of $\sqrt{1-|v/c|^2}$. They give no
positive lower bound. The clocks do not tell us the duration
of a particular crossing inside a write.

This comparison uses the declared hand frequencies, a common rate
and electric calibration and the specified routing through like
encounters. A universal slowdown tied to independently weighed
energy, a free trajectory with a measured distance and a light
signal timing the same trip remain untested. Reusing an electric
phase as gravitational time would assume the missing link.
