# Can the replies measure a distance?

**2b · A conditional upper limit, with no positive lower limit.**
The [two returns to 26](ANSWERS.md) exclude one rule for timing
an appointment between separated partners. A clock comparison
with separate departures and arrivals allows both steady and
expanding descriptions. If the two registered electric addresses
are comoving points on the same sphere about a third receiver,
the two replies also limit the sphere’s earlier radius.

[Measurements and checks](answers.json) · [Calculation](answers.py) · [Finite implications](Answers.lean)
· [Independent timing check](test_answers.py) · [Replay both directions](ANSWERS.md#replay-the-replies)

## 2a · Which intervals have hand readings?

The [same settlements](manifest.json) record a reset when a load
changes during a write. Follow each hand from its reset to the
sign read on its last transfer, keeping intermediate resets.
For the sender use the launch through return. For each tested
relay use arrival through departure. The two comparisons may
occupy one write and leave no complete interval. Use only spans
ending by write 52 or earlier settlement, where the [hand
predictions](EXCHANGE.md) have independent numerical checks.
No sign outcome enters selection. Keep one copy of each sign by
home of readout and write within a history.

Use the [L1 calibration](CLOCK_FIT.md) of 0.525344 radians
per period and the [modular reference](MODULAR_CLOCK.md).
The phase corresponds to about 0.478 modular units per
period for that algebra without extra turns. The hand can
leave the origin on the final write. The conditional
probabilities use the recorded operations and the calibrated
transport law. Test zero phase and adding one increment per
sign, holding that transport fixed. Positive log gains favour
the L1 prediction. The individual 95 percent outer limits
use the [same likelihood bound](CLOCK_FIT.md) over a single
turn with a common per-period phase in each panel.

| L2 signs | Count | Gain over zero | Gain over extra | Phase in radians |
|---|---:|---:|---:|---|
| Senders | 369 | 82.51 | 5.75 | 0.487–0.628 |
| Relays | 446 | 29.06 | −2.03 | 0.430–1.217 |
| Union | 809 | 111.46 | 3.48 | 0.496–0.658 |
| 26 and 30 on these trips | 3 | 0.72 | −0.03 | Entire turn |

The relay sample prefers the extra increment in this comparison.
The two samples share six signs. The union supports a running
clock under the calibration. At 26 the first hand lasts three
periods, ending with minus at 27 on write 6. The second lasts
two periods, ending with minus at 29 on write 15. The first
visit to 30 fits inside write 4. The second yields one period
and minus at 29 on write 14. A reset-to-sign span supplies
neither the phase within an appointment nor the speed of a
signal between homes.

## A test without fitting any angular position

For a proposed causal description let time increase along
each transmitted signal. Assume a common chart time and that
home i makes its comparison on seam e at

$$
t_{ie}(w)=T_i w+\phi_{ie}.
$$

Each period and each offset may differ. This equation uses
**one instant at the home for sending and receiving** on
that seam, repeated with the same phase. Assume the six
observed crossings carry information locally from the holder
to the next holder. The Boolean test establishes dependence
on the decisions. Localizing each comparison at these two
points is an extra premise. A shared instrument spanning
both participants can evade it.

Follow an edge from i to j on the early trip at w. On the
reverse trip it goes from j to i at z. The sum of the two
travel durations is

$$
[t_{je}(w)-t_{ie}(w)]+[t_{ie}(z)-t_{je}(z)]
=(z-w)(T_i-T_j).
$$

Each duration is nonnegative. The actual gaps in first-trip
order are 12, 11, 10, 9, 8 and 7. Hence

$$
T_{26}\ge T_{29}\ge T_{31}\ge T_{30}\ge T_{25}
\ge T_{27}\ge T_{26}.
$$

All six periods agree. Each sum is zero, forcing all twelve
durations to vanish. In a Lorentzian chart with time strictly
increasing on every nonconstant future causal path, distinct
fixed locations cannot realize this interpretation. The proof
uses no sign likelihood and no assumption of prompt light.

As a check, for a common period T the two sender intervals
together span exactly 5T. At each intermediate home the two
waits together span T because the same slots are visited in
opposite order. This accounts for the entire 5T. The
[independent linear program](test_answers.py) gives zero
maximum minimum travel duration. Dropping the last inequality
restores a positive value. The [algebra](Answers.lean) also
bounds the effect of variable phases. With each event within
$\epsilon$ of its affine time, and $u_j$ the sum on edge j
with gap $g_j$, one has

$$
\sum_{j=1}^6 u_j/g_j \le 4\epsilon\sum_{j=1}^6 1/g_j.
$$

## Positive travel time in two timing descriptions

Now distinguish outgoing information from later receipt at
the same visit. For a timing control assign the home periods
equal duration one, synchronized within this chart. Use the
legal disjoint stages of the recorded slots. With K stages,
stage j counted from zero sends at fraction $(j+1/4)/K$ and
receives at $(j+3/4)/K$. Every earlier stage completes before
the next. All incoming comparisons from the previous write
can also precede the next period's comparisons. These are
assignments of times to the order.

Place home 0 at the centre. Give each other address its
supplied unit bearing times comoving radius R. Use light speed
one and scale factor $\exp(ht)$ starting at one. For an edge
of unit-radius chord b the available comoving distance is
the integral of $\exp(-ht)$ from sending to receipt. For
$h\ge0$ it is smallest on the final period. Take R to be
half the minimum of this allowance divided by b across all
edges, including those incident to 0.

On L2-6093 the 14 stages permit R of 0.017857 for a steady
chart or 0.015143 at $h=0.001$ in units of light travel per
period. Both choices have slack for every contact. The
[check](test_answers.py) tests every label of all eight
histories. These are supplied scales. This control does not
derive the [travelling phase](TRAVEL_CLOCK.md), loop response
or a field at these locations. It only shows why the timing
exclusion depends on the identification of the two instants.

## What can the two electric addresses constrain?

Use only the dependence of a later receipt at A on an
earlier launch and a response at C, localized at comoving
addresses. Give the sender's labels an ordered sequence of
periods with nonincreasing comoving light range per period.
Emission and receipt can occur anywhere within their respective
periods. Keep all possible processing time. If C spends
a measured wait in between, it uses some of the same optical
budget. With X the remaining light range at the start of that
wait and Y at its end, the return budget for two legs is
reduced by $X-Y\ge0$. The table takes its conservative lower
limit zero because these records supply no positive lower
limit on the wait in optical units.

Assume a finite remaining comoving light range. If the launches
are at labels s and u and the second receipt at v, set
$m=u-s-1$ and $n=v-u+1$. After the first launch at least m
whole periods precede the second launch period. The next n
periods cover the entire later exchange. Nonincreasing
increments allow at most $n/(m+n)$ of the first launch's
remaining range in that later window. This uses the average
over the first m whole periods and discards any later tail.
For equal sender proper periods T in flat de Sitter, put
$q=\exp(-HT)$. The fraction is at most $q^m(1-q^n)$.
Maximizing at $q^n=m/(m+n)$ gives an upper limit independent
of the unknown positive rate.

Now add a third receiver's interpretation of the two
[initial memory terms](MOMENTS.md) as localized stations on
the **same comoving shell**. Let b be the chord between their
two unit bearings. Twice the comoving separation must fit
in the later budget. Hence the shell radius in units of the
remaining light range at first launch is bounded above by
the corresponding fraction divided by $2b$. For flat de
Sitter this is the physical radius in horizon units at that
epoch. It is a statement in the assumed chart, with the
receiver centred at 0. It does not identify the home of a
measurement with a physical position by observation alone.

| L2 | A, C | m | n | Chord | Decreasing periods | Equal proper periods in de Sitter |
|---|---|---:|---:|---:|---:|---:|
| 6093 | 26, 30 | 9 | 3 | 0.36169 | 0.34560 | 0.14580 |
| 7093 | 237, 236 | 21 | 3 | 0.31972 | 0.19549 | 0.07677 |
| 8093 | 97, 96 | 17 | 19 | 0.28399 | 0.92922 | 0.47486 |
| 9093 | 35, 44 | 2 | 3 | 0.30832 | 0.97303 | 0.52824 |

Radius limits round outward. For 26 the maximum optical
fraction is $27/256$, checked in [Lean](Answers.lean).
The strongest limit is 7.677 percent for the 237 comparison.
This is one finite link from recorded replies to a limit
on a proposed sky. It supplies no positive distance. The
[spacetime clock proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2009)
still requires the optical clock identification and evidence
of positive growth. An independent bound on the latency of
each leg or a common speed calibration would distinguish
more of the surviving readings.
