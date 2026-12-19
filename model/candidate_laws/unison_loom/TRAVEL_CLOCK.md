# Which travel times predict the signs?

**2a · The strongest contrast comes from long exposures.**
In four settled histories an expanding chart with a fixed
comoving route and optical period ratio 0.999 loses 25.10
natural log units against the steady hand calibration.
Allowing a free common frequency reduces the lower bound
to 3.94. Slow growth at ratio 0.9999 is unresolved. An
unmeasured change of route can preserve all sign probabilities
even under the faster expansion.

[Which signs](TRAVEL.md) · [Predictions and controls](travel_rates.json)
· [Continuous bound](travel_profile.json) · [Tests](test_travel.py)

## 2b · Travel freely from one appointment to the next

The [previous construction](CUTOFF.md) checks the causal
direction of every local transfer. Test an additional physical
hypothesis. Let the phase of the transported hand accumulate
at a common frequency per unit of its own proper time. Assume
free motion on each leg, allowing impulses at appointments.
In the steady chart use the square root of the Lorentz interval
on each leg and add the results. The
[OPH proper time theorem](../../../Lean/Time/ProperTimeCalibration.lean)
checks this clock calibration on a supplied affine timelike
history. An itinerary that changes direction has multiple legs.

In [conformal coordinates for de Sitter space](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S4.html)
write w for the inverse scale factor. Its slope is −g
in units of a comoving period. For a timelike leg of optical
duration t and comoving distance d with endpoint inverse
scales u and v, use

\[
 A=\frac{2}{|g|}\operatorname{asinh}
 \frac{|g|\sqrt{t^2-d^2}}{2\sqrt{uv}} .
\]

One derivation maximizes the integral of
\(\sqrt{1-|x'|^2}/w\) at fixed endpoints.
The integrand is strictly concave in velocity. Constant
momentum gives a straight spatial direction with optical
speed \(p w/\sqrt{1+p^2 w^2}\). Integration gives
\(d/t=p(u+v)/(\sqrt{1+p^2u^2}+\sqrt{1+p^2v^2})\).
The elapsed time is the integral of
\(1/(w\sqrt{1+p^2w^2})\). Evaluating it at the endpoints
and eliminating p gives the expression above, including
the rest limit. The [independent calculation](test_travel.py)
solves for p and integrates numerically on all hand arrows
at four periods including the first and last.

Use the actual comparison orders in the [original chart](cutoff_events.json).
For the second placement below use the same recorded appointments
at new positions fixed without reading any signs. Keep the
slot fractions fixed on that placement. This table shows
lower bounds on the steady phase forecast's log advantage
over any common free-leg frequency from 0 to \(2\pi\).
The 7,425 outcomes are the same in each column.

| Period ratio | Original offsets | New fractional slots |
| --- | ---: | ---: |
| 1 | 185.73 | 109.26 |
| 0.999 | 183.84 | 110.62 |
| 1.001 | 220.20 | 156.17 |

The [original results](travel.json) allow an independent
sensitivity check. Let every sign use *any* nonnegative phase
up to its free-leg bound at the L1 rate. The relaxed envelope
is inconclusive. A [test chosen before each sign](ROUTE_CLOCK.md)
uses the allowed probability interval more tightly. It challenges
the L1 rate even with adjustable motion. The first-write and later unmoved signs
alone are also inconclusive with a free frequency. Removing
the longest settlement still leaves a lower bound above 154
on the original expanding chart. The failure concerns these
placements and the free-leg reading.

## 2b · A different placement with a common speed ceiling

The [second search](travel_chart.py) uses the home, appointment
and loop lists. It starts at the earlier sites. It does not use
which appointments exchange hands or any sign values. In the
[integer certificate](travel_chart.json) the positions have
resolution one millionth. An appointment slot now specifies
a fraction of its write's optical period. A later period
therefore changes the time available on the same route.

* Every hand leg spans less than 0.8 times its slot difference
  in units of the initial optical period one.
* Every other required link spans less than 0.845 times its
  slot difference. A link across a boundary has part of
  each of two periods. Both can be as short as 0.845.
* Opposite distances exceed 2. The original two-write
  opposite misses survive at periods no longer than 1.

These inequalities are simultaneous on all four spheres,
with a separate geometry per sphere. Straight legs at exactly
one speed were also tried, as was a common accumulated age at
each meeting. Those searches did not give a certificate.
No impossibility follows from that numerical failure.

There is a speed lower bound in this class of placements.
Trace a path through the ordered contacts of a single write.
It can follow either outgoing strand at an appointment. If
every hand speed is at most v, the separation of the endpoint
homes is at most v in the first period. This is a spatial
bound, so use either orientation. On L2-9093 the sequence
6, 101, 186, 191, 217 connects opposite homes in four such
comparisons. Thus \(4v>2\). The other histories have
five-step witnesses. The [four-step proof](Travel.lean)
bounds the largest required speed. A single recorded hand
need not have followed the whole chain.

### A control that preserves the sign law

Allow a single unmeasured turn at the midpoint in optical
time of a leg. For a chord x and target length L greater
than its norm, choose a transverse displacement y of
length \(\sqrt{L^2-|x|^2}/2\). The two displacements
\(x/2+y,x/2-y\) then each have length L/2.
The [identity](Travel.lean) and [numerical check](test_travel.py)
give a construction for every hand leg. It introduces no
additional seam or observed exchange. It does introduce
unmeasured motion and acceleration, including the need
to maintain the speed in a changing scale factor.

Keep the speed at 24/25 of light throughout, adjusting
the bend every period. Even at the shortest optical period
the available length per slot is \(0.845\cdot24/25>0.8\).
Every travelling clock then ages by 7/25 of the comoving
proper time, including when the hand changes which home
it follows at a contact. Set the common intrinsic frequency
to 25/7 times the calibrated phase per write. All paths
now give precisely the reference probabilities on a steady
chart, on the expanding chart starting at 1 with ratio
0.999 and on the contracting chart starting at 0.845
with ratio 1.001. The same equality holds at the declared
phase if it is used in both descriptions.

This is an ambiguity in the readings. No such bend or
acceleration has been measured. These clocks do not
identify the hand's modular parameter with the optical
current's parameter. The [direct identification](CUTOFF_CLOCK.md)
remains disfavoured under its own premises.

## 2a · Hold the path fixed as the clock advances

At the initial period one take speed 4/5, setting the
same-length rule on every segment including any unresolved
turn. Keep the comoving track and its optical fractions
fixed on successive visits. Write index n starts at zero.
The new speed is \(0.8 q^{-n}\). Its proper duration per
write is \(\sqrt{1-0.64 q^{-2n}}\). This factor is the
same across every possible exchange history on that write.
The intrinsic angular rate is initially the L1 estimate
0.525344 divided by 0.6. The expanding example is timelike
for all active writes including those beyond the sign
window. All three ratios in the next table have valid
placements for the complete histories.

For each sign sum the proper factors from its previous
reset to its measured trigger. Use the [analyser](CLOCK_FIT.md)
and the actual outcome. Positive log likelihood differences
favour the steady phase at the L1 rate.

| Optical ratio | All 7,425 signs | Lower bound with free frequency | Later 2,153 signs with frequency fitted through 24 |
| --- | ---: | ---: | ---: |
| 1 | 0.00 | −0.02 | 0.06 |
| 0.9999 | 0.15 | 0.02 | 0.07 |
| 0.999 | 25.10 | 3.94 | 10.23 |

For 0.999 the 5,272 early signs contribute 0.74 to the
fixed-frequency comparison. The 626 signs with exposure
starting before boundary 24 and ending after contribute
21.62. The other 1,527 contribute 2.75. The L1 reference
is separate. The later comparison fixes the candidate
frequency from the first 24 writes and leaves all later
outcomes out of that fit. A hand may already have been
running at 24. Signs inform no subsequent settings in Loom.
These are retrospective conditional predictions given
the recorded settings. The records had been used before.

Other [trial histories](travel_rates.json) include controls
that fail timing. At initial speed 0.96 a fixed track in
the 0.999 chart would require superluminal motion by
write 42. A ratio of 1.001 starting at period one loses
at least one opposite miss by write 4. Neither is a
complete rival with the stated constraints.

## How the likelihood bound was checked

In [the calculation](travel.py) and [growth search](travel_profile.py)
use one common frequency from 0 to \(2\pi\) per proper period.
Write the phase as \(\omega F(g)\), where F sums the proper
durations in that exposure. The derivatives of
\(r=\sqrt{1-z}\) with \(z=0.64 e^{2ng}\) are
\(-nz/r\) and \(-n^2z(2-z)/r^3\). Both derivative magnitudes
increase with g. On a rectangle of half-widths h in growth
and k in frequency the nonlinear phase remainder about the
centre is at most

\[
 kh\max|F'|+\tfrac12\omega h^2\max|F''|.
\]

Use the tangent bound on log probability. Keep the signed
linear terms until summing over signs. For each sign bound
the remaining probability error by the interference magnitude
times the squared phase excursion divided by two, plus
the absolute first derivative times the phase remainder.
Add \(10^{-7}\) to each candidate probability and allow
another \(10^{-7}\) on the log bound. Calculations use
floating point. The allowance tests numerical sensitivity
and cannot certify every modelling or transport error.

For fixed hypotheses conditional on the settings, the ratio
of the reference likelihood to the supremum over a set
containing the true parameter has expectation at most one.
Use a one-sided log threshold of \(\log 20\). On the
specified speed and track class, every tested growth from
**0.000885 through −log(0.999)** per comoving period exceeds
that threshold, including all intervening rates by the
[interval bounds](travel_profile.json). This is a conditional
exclusion in that range. It gives no universal error rate
for the exploratory choice of experiments or a bound on H
in physical units.

## Reproduce

~~~sh
for step in travel travel_chart travel_rates travel_profile travel_repeat
do
  python -B -m "model.candidate_laws.unison_loom.${step}"
done
python -m pytest -q model/candidate_laws/unison_loom/test_travel.py
cd Lean && lake env lean ../model/candidate_laws/unison_loom/Travel.lean
~~~

The Lean file verifies the listed algebraic implications.
The numerical likelihood and trajectory calculations have
independent Python checks. A future comparison must measure
something sensitive to the intervening motion or calibrate
the same travelling reference independently. A clock of
unknown rate on an unmeasured path leaves the ambiguity
above even on exactly the same sign law.
