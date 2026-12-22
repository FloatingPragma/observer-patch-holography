# How much time can pass on the same moving hand?

**Two moving intervals together last at most one reference
unit in a flat chart that reproduces the second pair of contact
brackets.** This is conditional.
If the hand accumulates more proper time, either the metric
must allow an extra connection or the proposed timing model
must change. No physical echo or delay was measured here.

[Retrospective plan](PLAN.md) · [Reader](read.py)
· [Routes and bounds](results.json) · [Second traversal](test_read.py)
· [Finite implications](Brackets.lean)

## 1 · 2a · From opening load to first read

Use only the [earlier](../seat_wave/LAUNCH.md) and
[repeat](../seat_wave/STAY.md) ordinary L3 Thread deliveries.
Receivers 0 and 1279 agree at their seals 173 and 169 on
1963001, 700 and 696 on 1973001. We use the first 97 active
writes from each settlement. The active histories ran through
125 and 652. Each origin counts $\pi/(6\ln 3)$ per active
interval on its own reference clock. Compare the reports at seal.

Follow each initial vacancy or double using both endpoints'
slot words. On a swap continue at the other home. A like
encounter loses the unique identity of the charge. At
cancellation end the charge path but follow its hand to the
actual detector at that write's close. Check the read mask.
No sign value enters the selection or the timing bound.

| Start | Opening non-singles | No release by cutoff | Like encounter before release | Fewer than two moving writes | Keep |
|---|---:|---:|---:|---:|---:|
| 1963001 through 65 | 383 | 37 | 128 | 170 | 48 |
| 1973001 through 63 | 362 | 56 | 118 | 140 | 48 |

Apply exclusions left to right. Count a moving write once
if at least one transfer takes place. Exclude the whole
cancellation write from these counts. The [hand reader](../seat_clock/clock.py)
tests the corresponding signs separately.

## 2b · Comparisons to home 0

Use the [appointment order](../radial/RADAR.md), allowing
either prior history to continue on either side of a contact.
At each live close on a route compute p, the last active
close of 0 that can reach it, and f, the first active close
of 0 it can reach. Include intermediate contacts at every
home. Keep all pairs of live closes with both brackets complete
in the prefix. No initialization or later delivery supplies
a missing end. A chain of opportunities need not carry a
message. In particular these times differ from those of
[journal copies](../seat_diamond/INFLUENCE.md).

In a flat inertial chart put 0 on the time axis, one reference
interval per proper unit and $c=1$. Write $P=t-|x|$ and
$F=t+|x|$ for the optical times on 0's clock. Assume recorded
paths imply causal access. The lower endpoint then has
$P_i\ge p_i$, and the upper one has $F_j\le f_j$.
Suppose additionally that 0 at $p_j+1$ cannot reach j and
that i cannot reach 0 at $f_i-1$ even in the chart. Then
$P_j<p_j+1$ and $F_i>f_i-1$. We use weak inequalities.

For a traveller passing through the closes, let $\tau$ be
its proper duration. Each causal segment obeys
$\delta\tau^2\le A\,\delta P\,\delta F$ with $A=1$ in
the flat chart. Cauchy–Schwarz and the endpoint bounds give

$$
 \tau^2\le A(P_j-P_i)(F_j-F_i)
 \le A(1+p_j-p_i)(1+f_j-f_i)=AB .
$$

[The finite proof](../radial/Radar.lean) checks the segment
and accumulation steps. Other clocks or metrics require
their own bound A. Now grant one common duration s per moving
write and r per waiting write in 0's units. Between the two
closes count m moving writes and w waiting writes. The necessary
inequality is $(ms+wr)^2\le AB$. Each comparison uses its own
sphere. Common rates are supplied hypotheses.

| Start | Moving only, conflicts at unit rate / pairs | Mixed | Waiting only |
|---|---:|---:|---:|
| 1963001 | 12 / 109 | 63 / 109 | 1 / 9 |
| 1973001 | 4 / 80 | 22 / 60 | 0 / 4 |

Only 9 and 7 of the respective 48 routes have a complete
moving-only span. Counts of overlapping pairs give no
independent trials.

### Which constraints matter at arbitrary rates?

As a follow-up, divide each left side before squaring by
$\sqrt B$. Remove a constraint only when another bounds both
nonnegative coefficients at least as strongly. Integer cross
products verify that these six witnesses cover all the pairs
at any $s,r\ge0$ under one common A per sphere. Some can
still follow from combinations. Entries show the close label,
home, p and f.

| Start | Opening home | First close | Last close | m | w | B |
|---|---:|---|---|---:|---:|---:|
| 1963001 | 969 | 9, 1053, 1, 19 | 12, 1076, 2, 19 | 1 | 2 | 2 |
| 1963001 | 271 | 3, 269, 2, 7 | 5, 266, 2, 8 | 2 | 0 | 2 |
| 1963001 | 969 | 8, 1045, 1, 18 | 12, 1076, 2, 19 | 2 | 2 | 4 |
| 1963001 | 188 | 13, 592, 7, 21 | 19, 98, 12, 24 | 5 | 1 | 24 |
| 1973001 | 1194 | 20, 543, 12, 28 | 22, 541, 12, 28 | 2 | 0 | 1 |
| 1973001 | 1194 | 19, 543, 12, 27 | 22, 541, 12, 28 | 2 | 1 | 2 |

At $A=1$ the moving-only inequalities require $s\le\sqrt2/2$
and $s\le1/2$ respectively. On the first history a separate
waiting pair already requires $2r\le\sqrt2$ at home 1053 on
9–11. A unit waiting rate fails regardless of motion. On the
second, $r=1$ would require $s\le(\sqrt2-1)/2$.

### Which missing comparison would change the conclusion?

The [additional-path proof](Brackets.lean) uses only two
absences per moving witness. A colon between home and label
denotes the close on that home's own clock.

* The double from 271 visits 269, 264 and 266 on closes
  3–5, with three and two transfers. It releases at 262 on 9.
  If $\tau>\sqrt2$ in the flat interpretation, at least one
  additional connection must exist, $0{:}3\to266{:}5$
  or $269{:}3\to0{:}6$.
* The vacancy from 1194 visits 543, 540 and 541 on closes
  20–22, with one and two transfers. It releases at 541 on 23.
  If $\tau>1$, the chart must add $0{:}13\to541{:}22$
  or $543{:}20\to0{:}27$.

For example, allowing all extra causal relations, the two
endpoints alone can have their label times at a constant
radius of one light interval and the same direction. This
gives two proper units on a stationary path and respects the
positive relations to 0 in these two rows. It supplies no
separation between the homes. Alternatively, widening each bin
by h per side adds $2h$ to each factor of B. At $A=1$ two full
units require $h\ge1/2$ for the repeated bins. This allowance
also removes the individual moving conflict for 271. Neither
control constructs a chart for the whole order.

The shared comparisons constrain a proposed clock and optical
interpretation together. A measured calibration of light access
and of the transported hand as proper time remains open. No
spatial dimension, acceleration or gravity follows from these
inequalities alone.

## Reproduce

Use the [verified extracts and original replay](../seat_wave/REPLAY.md).
The reader checks both file digests per start. One traversal
follows reciprocal slot words. A second advances all charges
together and checks the route and release address. The two
bracket sweeps use independent appointment traversals.

~~~sh
d=model/candidate_laws/unison_thread/seat_radar
python -m model.candidate_laws.unison_thread.seat_radar.read | cmp - "$d/results.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Brackets.lean")
~~~
