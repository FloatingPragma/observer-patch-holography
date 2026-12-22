# Can a closed route draw unlimited work?

Homes 0 and 79 on a settled Level 1 Unison Spindle sphere can
compare the same four electric readings with a prediction from
two corner traces. The loads return to their starting values at
every turn. The electric readings can grow without a fixed bound.
The final law remains open.

## 1 · Substrate

Here is a counterexample to a finite closed supply for the
[quadratic electric cost](../../unison_loom/ACTION.md). It uses
the ordinary rule with a supplied opening and conditioned offers.
It concerns the support of the ideal rule, with exact arithmetic
and independent Gaussian draws. The finite replays below test the
calculation on floating point hardware.

Use the 80 triangles as homes. Orient each of the 42 corner rings
so the two rings at an edge traverse it oppositely. Write \(C\)
for signed edge by ring incidence with the first corner in the
instrument's orientation. Mark each corner by its edge distance
from corner 0 capped at four. Call the marks \(h\) and prescribe
the lower homes' gains \(f=Ch\).

Every triangle either has equal marks or two distinct consecutive
marks. Its gains therefore all vanish or consist of one gain,
one loss and a zero. Put two units at each home that sends first,
one where it receives first. Put one everywhere else except at
home 40, which starts empty. All three of its corners have
distance at least five. Its neighbours have constant capped mark
and hold one throughout. Keep the ballot fixed.

At each requested move the sender has two and the receiver one.
Give the larger share to the receiver. At every other unequal
contact give it to the larger holder. No strict repair occurs.
All homes return to their opening loads. A stationary control
keeps the larger share in place everywhere.

At every contact the common electric offset cancels in the
difference of the offers. Each required sign has probability
one half even given the full past. For \(b\) unequal contacts per
turn the prescribed word of length \(N\) thus has probability
\(2^{-bN}\) conditional on this opening and ballot. Both also
have positive probability under the ordinary initialization.
Sorting just the prescribed pairs samples this conditional law.
It leaves the mean of each pair unchanged. Release the offers
after the word. Until a strict repair, move a double along a
shortest path to a vacancy and hold elsewhere. Interior homes
are single. Each bounded block has a positive uniform chance to
finish this one repair, so settlement follows almost surely.
The construction needs no infinite sequence of selected signs.

### A bound for every set of loop angles

Write \(c_e=\operatorname{Im}\operatorname{tr}_3 E_e\). The
[connection](../../unison_loom/connection.py) gives
\[
 c'=c+f-Cw,\qquad
 w_a=\frac{2}{d_a}\frac{2\operatorname{Im}\operatorname{tr}_3 W_a
       -3\operatorname{Im}\operatorname{tr}_2 W_a}{5}.
\]
Here \(d_a\) is the ring length and \(W_a\) the oriented return.
Reversing the ring reverses both signs. The blocks are unitary,
so \(|w_a|\le 4.8/d_a\). The following counts are enough to
check the bound by hand.

| Ring length | Absolute coefficient in \(C^Tf\) | Rings |
| --- | --- | --- |
| 5 | 0 | 1 |
| 5 | 1 | 5 |
| 5 | 2 | 5 |
| 5 | 5 | 1 |
| 6 | 0 | 20 |
| 6 | 2 | 10 |

There are 60 unit gains in absolute value. Thus
\[
 f^T(c'-c)\ge 60-4.8(20/5+20/6)=24.8.
\]
Start at zero field. Projection on the central generator of
squared norm \(1/6\) and Cauchy–Schwarz give
\[
 K_N=\sum_e-\operatorname{tr} E_e^2/10
 \ \ge\ \|c_N\|^2/12\ \ge\ (24.8N)^2/720.
\]
The bound holds for either orientation. The potential lies in
\([0,88.8]\). The same [action bound](../../unison_loom/ACTION.md)
gives \(H_*\ge(1-1/\sqrt3)K\) for the mixed energy. For an
independent check, work credited before the loop kick is at least
\([24.8N(N-1)+60N]/12\), by summing
\((2f^Tc+60)/12\). Midpoint work sums \(f^T(c+c')/12\)
and is at least \(24.8N^2/12\).

## 2a · Observer measurements and effective quantum fields

Follow the four sides between corners 0, 15, 10, 24 and 2, with
signs along the rise in the marks. Reverse these signs for the
reverse preparation. For this signed sum \(r\), \(r^Tf=4\)
and the interior coefficients of \(r^TC\) cancel. Each endpoint
has degree five. The circuit predicts at least \(2.08N\) and the
hold predicts at most \(1.92N\) for the noiseless projection.

The observers use the recorded gains and the two endpoint
loops to predict the projection. They withhold the last selected
closing and the next opening mean, then average the two. Both
exist because consent has yet to occur. In the declared meter
units each has independent noise of variance 3 per edge. The
average has standard error \(\sqrt6\) on the walk and \(\sqrt{90}\)
on the 60 edges. For projection \(a\), add
\(N(39/25)\sum_i(2(a^TC)_i/d_i)^2\) to the variance of
the difference to include the loop reader's noise. The means,
the closing errors and the loop errors are independent of the
offer differences that drive the preparation.

| Seed | Repeats | Direction | Walk prediction | Walk reading | Hold reading | 60 edges | Hold on 60 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 31100008 | 8 | 1 | 26.97 | 29.19 | 1.25 | 380.60 | -12.81 |
| 31100032 | 32 | 1 | 117.99 | 123.24 | 1.58 | 1771.06 | 16.90 |
| 31100064 | 64 | 1 | 253.98 | 251.58 | 1.03 | 3650.47 | -7.22 |
| 31100128 | 128 | 1 | 515.78 | 508.39 | 3.03 | 7415.59 | 15.14 |
| 31101008 | 8 | -1 | 26.17 | 27.25 | -0.32 | 389.98 | -4.33 |
| 31101032 | 32 | -1 | 121.47 | 123.36 | 0.82 | 1750.86 | -17.74 |
| 31101064 | 64 | -1 | 240.92 | 241.53 | 2.29 | 3564.38 | 10.70 |
| 31101128 | 128 | -1 | 503.11 | 501.99 | 2.03 | 7413.07 | 3.77 |

These are paired controls with shared noise. The largest absolute
prediction error on either projection, counting the controls, is
1.402 standard errors. A [separate replay](../../unison_loom/circuit_work/README.md#replay-both-laws)
gives the same maximum with four different entries at 128 turns.
The number of releases is too small to infer a distribution of
rare openings.

## 2b · Emergent consensus universe

Any conserved finite launch budget that dominates \(aK-b\)
with fixed \(a>0\) and finite \(b\) on these prefixes fails for
large enough \(N\). This includes a store bounded below coupled
to either energy above. The loads alone cannot pay for the field.
An external source, a different energy calibration or feedback
that changes the allowed transfers escapes the argument. A
nonconserved field cost can describe a driven experiment.
Two alternatives test the premises separately.
[Reserve](../../../archived_laws/unison_reserve/README.md) limits spending and
fails the fair tie. [Ring](../../../archived_laws/unison_ring/README.md) keeps
the tie and changes which full turns the meter counts.
The shared histories supply no identification of elapsed proper
time, inertia, particle species or gravity.

### Replay

The Spindle manifest SHA-256 is
`458fa5df45dba111e968678cb01f19578d6957391b6c0624ba757b1f0e4d3c44`.
The [matched Loom control and replay commands](../../unison_loom/circuit_work/README.md)
use the same contact kernel. The [audit](../../unison_loom/circuit_work/audit.py)
uses home 40, directed triangle sides and a separate distance
calculation. It also checks the nonlinear recurrence as a
calculation on the law. Each receiver sees the same active
records through its own delivery.
