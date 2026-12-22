# Does a longer wait change the clock reading on the same crossing?

**We found a one-turn and a two-turn trip through the same three
homes in different electrical groups. Both recorded minus.** Their
joint probability is 0.733 under the ordinary clock and 0.723 if
the durations are interchanged. This pair cannot give a useful
rate estimate. The wider sample reveals how much the clock test
depends on calibrating the electrical phase.

[Follow-up design](DURATION_PLAN.md) · [Counts](census.json)
· [All early readings and both forecasts](duration.json)
· [Scores](contrast.json) · [Two-turn study](RELAY.md)

## 1 · Finding different waits

Take every launch from close 22 on the same three ordinary
settlements. Keep the [relay conditions](RELAY_PLAN.md) but
accept any positive number of turns from M's reset at $r$ to
B's answer at $s$. Stop tracking the deviation through B at
its first loss of isolation or transfer. It must go back to M.
M must have stayed single and unchanged up to that slot. B must
remain single after it through its active sign. A display at A
is optional. Check [forward and reverse traces](census.py) and
an [independent scan](duration.py) from the original launch
list. All three agree on every event.

| L3 start | 1 turn | 2 | 3 | 4 | 5 | Distinct replies | Ordered crossings with several waits |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1573001 | 870 | 105 | 13 | 1 | 1 | 990 | 31 |
| 1573002 | 253 | 35 | 5 | 0 | 0 | 293 | 6 |
| 1573003 | 933 | 115 | 18 | 1 | 0 | 1,067 | 40 |

There are 2,350 distinct B answers, including the original 255.
The 101 pairs through the same oriented link with different waits
reuse some signs. Count each B answer once. Through answer 75,
the length of the shortest run, there are 791 answers and 13
different-wait pairs. One pair also matches A and the sign of
the load across the high and low launch groups. Group assignment
uses the entire history, so it is available retrospectively.

## 2a · The matched early pair

On L3-1573002 the double follows 1078 → 1079 → 1076. All three
homes and 0 and 1279 agree on the measured active reports at
their seals. The reset words at 1079 are 52, 68, 40 on both
trips. Each interval is counted on 1079, with $\pi/(6\log3)$
per active write. It ends in a measurement at **1076**.

| Launch group | Reset | Answer | Slots at M and B, from 0 | B sign | Predicted plus | Swapped duration |
|---|---:|---:|---|---|---:|---:|
| Low | 24 | 25 | 0 and 0 | − | 0.14921 | 0.21659 |
| High | 56 | 58 | 2 and 1 | − | 0.13786 | 0.07766 |

For the last column give the single advance twice its ordinary
rotation and the two advances half each. Keep the actual pulse
positions, final link at the corresponding emission and subsequent
pulses. This is a rival prediction, with no change to any recorded
setting or sign. The observed log ratio is only 0.0150. The two
slots, electrical transport and pulse settings all vary. The
same address pair does not guarantee a constant electrical phase.

## 2b · What can be predicted across the earlier readings?

At 0 and 1279 verify both deliveries and independently propagate
the two blocks up to the measured contact. The first calculation
takes the incoming pulse sequence forward. The second propagates
the analyser backwards, including the remaining pulses at B.
Use opposite ends for gains and distinct link algorithms as in
[the two-turn calibration](CALIBRATE.md). Take the detector
contributions $a,b$ before summing. For any common extra phase
$\phi$, the difference in positive probabilities is bounded by
$2(|\Delta a|+|\Delta b|)$ since the amplitudes have modulus
at most one. The largest such bound through 75 is
$4.43\times10^{-8}$. All 791 answers survive the numerical gate.
Agreement of two implementations cannot prove exact arithmetic.

Remove the 87 answers in this window already checked on the
two-turn panel. We verified their signs and predictions separately.
On the remaining **704** answers compare the ordinary turn with
rate 0 or 0.8 on M throughout its wait. Everything else is fixed.
The table gives the natural log likelihood ratio in favour of
the ordinary calibrated prediction. Positive values favour it.
For each free column the rival can use its own best single
relative phase over the whole history. Both rate alternatives
change both block frequencies. These are retrospective comparisons
of existing histories, with no new claim of statistical coverage.

| Start | Plus / answers | Expected plus | Stopped | Stopped, free phase | Rate 0.8 | Rate 0.8, free phase |
|---|---:|---:|---:|---:|---:|---:|
| 1573001 | 54 / 228 | 52.36 | 15.72 | 1.99 | 0.62 | 0.08 |
| 1573002 | 69 / 258 | 57.72 | 30.83 | 6.01 | 3.04 | 1.16 |
| 1573003 | 55 / 218 | 48.95 | 28.51 | −3.66 | 0.99 | −1.89 |

The ordinary clock outpredicts the stopped clock with fixed gates.
**On the third history the ordering reverses when the stopped
rival may choose a phase.** There is no robust common rate
distinction here. Most exchanges last just one turn. Neither
this calculation nor the separate controlled [two-pulse test](../caps/REMOTE.md)
identifies a gravitational redshift.

### Bounding the rival

The [score](contrast.py) uses the probability of each actual sign,
subtracting $10^{-7}$ for the ordinary clock and adding it for the
rival. On the circle $u=(\cos\phi,\sin\phi)$ every padded rival
probability is affine in $u$. The log likelihood $L$ is concave
on the disk. At the centre angle of an arc with half-width $w$,
the tangent bound on that arc is

$$
 L(u)+w\,|\nabla L\cdot u'|+\tfrac12w^2\|\nabla L\|.
$$

This uses $\|u''\|=1$. The centre value is a lower witness for
the maximum. Keep all arcs whose upper bound reaches the best
witness. Subdivide until the maximum is bracketed to $10^{-5}$
in log units, with an extra $10^{-8}$ numerical allowance.
A free phase fitted separately at every contact would be a
different problem.

### Replay

Use the same [complete files](../compass/REPLAY.md) for export.
The census and final comparison can run from the compact records.

~~~sh
p=model.candidate_laws.unison_thread.ranging
d=model/candidate_laws/unison_thread/ranging
python -m "$p.census" | cmp - "$d/census.json"
python -m "$p.duration" ../runs/thread-compass-157 | cmp - "$d/duration.json"
python -m "$p.contrast" | cmp - "$d/contrast.json"
python -m pytest -q "$d/test_duration.py"
~~~
