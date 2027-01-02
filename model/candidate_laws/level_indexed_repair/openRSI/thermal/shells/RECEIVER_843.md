# One extra unit brackets two local clock intervals

## Forecast before native acquisition

**2b · OW-27 · bounded Level 202 opening 1477.** Start at placement
zero, with one unit per worker. Use the two [single donors](RADIAL.md)
on separate copies. X admits 8,192 units at 732 and Y admits 8,192
at 2124. After clearance, admit one unit at 843 and clear, 23 times
on each copy. Check both intake priorities and both traversals.

A search over individual walks from the archived final doors selected
843 and pulse 23. This is a replication of a calculated case. Let
A be 381 and B be 2013. Count only receipts of the last pulse.
Expect these strict orders along the unique payment chain.

* X gives B[2], A[1], A[2], B[3] at hops 58, 102, 104, 294.
* Y gives A[3], B[1], B[2], B[3], A[4] at hops 288, 472, 484, 502, 832.

Expect 1,694 and 1,595 payments respectively on pulse 23, counting
the payment to collection. On both copies the indicated gap at A
should include its payment to 320 and the next receipt from 320.
The earlier 22 admissions are part of the preparation. The last
pulse alone will be used for the time comparison.

## Results

**The two brackets occurred in all four priority and traversal
combinations.** They remove the need to synchronize opening or closing
cuts. An additional bracket rules out uniform time per receipt even on X
alone. A clock using the paid door can fit either orientation. For the
[proposed gravitational shift](HARMONIC.md#a-sign-test-on-the-very-same-receipts)
to hold, one particular gap at B must take more time than two others
combined if one local interval repeats at A.

[Native acquisition](acquire_843.py) · [Payment chains](receiver_843.json.gz)
· [Exact checks](receiver_843.py) · [Source counts](two_wells.json.gz)

### What A and B can compare

At clearance each working station holds one reserved unit. Admit one
more at 843. There is only one unit available to spend. After each
payment there is exactly one possible next payer until collection.
The acquisition consumes every new issue and matching receipt in local
book order. The archive lists the sequence of payers, ending with the
payer to collection. Consecutive names identify both sides of each
internal payment. The [reader](receiver_843.py) checks the next door at
every station from the opening, the donor counts and all intervening
pulses. Only 843 receives laboratory funding during this sequence.

These are **all** visits to A and B on pulse 23, in order. Hop numbers
index payments from the initial grant. They carry no unit of time.

| Trial | Ordered receipts (hop in parentheses) |
|---|---|
| X | B1 (38), B2 (58), A1 (102), A2 (104), B3 (294), B4 (296), B5 (330), A3 (404), A4 (406), A5 (516) |
| Y | A1 (284), A2 (286), A3 (288), B1 (472), B2 (484), B3 (502), A4 (832), A5 (834), A6 (836) |

The 22 earlier pulses prepare the hands, with clearance after each.
They cost 22 units of funding on each copy. In particular **pulse 22
visits neither station** on either copy. The selection of pulse 23
used the archive and service recurrence. There is no claim of a
self-starting source or a random sampling frequency.

### A clock test allowing arbitrary positive delays

Assume each copy admits a stationary affine comparison during pulse 23.
Write $\rho$ for the rate of A relative to B, so a duration at B is
multiplied by $\rho$ in A's units. The origins, rates and all positive
delays can differ between the copies. Use the causal order of the
payments. Define four proper intervals from the table.

* On X let $a_X$ be A1 to A2 and $d_X$ be B2 to B3.
* On Y let $a_Y$ be A3 to A4 and $s_Y$ be B1 to B3.

Strict enclosure gives

$$
 a_X < \rho_X d_X,\qquad \rho_Y s_Y < a_Y,\qquad
 \frac{\rho_X}{\rho_Y}>\frac{a_X}{a_Y}\frac{s_Y}{d_X}.
$$

**A minimal test.** If $a_X=a_Y$, the gravitational ordering
$\rho_X<\rho_Y$ requires $d_X>s_Y$. Only one gap must exceed
two combined at B. More generally the necessary condition is
$d_X/s_Y>a_X/a_Y$. Both ratios compare intervals at the same
observer. No delay subtraction or shared timing of the grant enters.

Why try equal a? In each case the open interval at A starts with
its issue to 320 and ends on a receipt from 320. But the previous
payer differs, and on X the payment comes straight back while on Y
it makes a long excursion. Equality is a calibration to test. No
identification of this chain with freely propagating light is assumed.

### A failed clock and two clocks that fit

The full order includes **B3 to B5 inside A2 to A3 on X**. Giving
each station any fixed duration per receipt would require $\rho_X$
both above A's unit divided by B's and below half that ratio. Even
allowing every gap an independent relative error $e<1$ about its
station's unit requires $2(1-e)^2<(1+e)^2$, or
$e>3-2\sqrt2$ (over 17.15%). Thus the uniform clock cannot be used
to select the sign.

Instead price a gap between receipts by the neighbour paid during it.
At A use positive durations $(a,b,c)$ for $(320,434,444)$ and at B
use $(d,e,f)$ for $(1872,2130,2156)$. Keep these six values fixed
between trials. The complete orders of A and B admit exactly

$$
 \frac{a}{d}<\rho_X<\frac{b}{e+f},\qquad
 0<\rho_Y<\frac{a}{e+f}.
$$

Indeed on X, with B2 at zero in A's units, put A2 strictly between
$\max(a,\rho_X(d+e+f)-b)$ and $\rho_X d$. On Y center B1 to B3
inside A3 to A4. All other local dates follow from the assigned
prices. Insert all remaining postings between their neighbours in
the chain, allowing arbitrary positive gaps and no prescribed
durations at the other stations. This proves sufficiency on the
specified comparison.

| A prices | B prices | $\rho_X$ | $\rho_Y$ |
|---|---|---:|---:|
| 2, 3, 2 | 2, 1, 1 | 1.1 | 0.9 |
| 3, 3, 3 | 4, 1, 1 | 0.9 | 1.1 |

With $d\le e+f$ only the first orientation survives. The second
price table also admits rates arbitrarily close to 1 on opposite
sides. These examples show feasibility. They supply no measured clock.

### Does the extra funding reverse the harmonic prediction?

The original [harmonic calculation](HARMONIC.md) gives
$\Psi_A-\Psi_B$ between 331.92 and 331.94 on X and between
$-326.49$ and $-326.47$ on Y. We can check its sign even if the
calculation includes the probe payments. Here are the **additional**
issue counts, cumulative since donor clearance.

| Trial | Through pulse | Maximum at any station | At A | At B |
|---|---:|---:|---:|---:|
| X | 22 | 76 | 21 | 11 |
| X | 23 | 81 | 26 | 16 |
| Y | 22 | 83 | 29 | 14 |
| Y | 23 | 94 | 35 | 17 |

Write $P$ for the adjacency divided by three with collection omitted.
It has nonnegative entries and row sums at most one. By the binomial
series $\sqrt{L}=2\sqrt{I-P}=2(I-S)$, where
$S=\sum_{n\ge1}c_nP^n$ with $c_n>0$ and $\sum c_n=1$. The series
converges absolutely since those coefficients sum to one and P has
maximum row sum at most one. If N counts additional issues up to any
cut, $0\le (SN)_i\le\max N$. Thus the change of the contrast obeys

$$
 |\delta(\Psi_A-\Psi_B)|\le
 \frac{2}{3}\left(\max(N_A,N_B)+\max N\right)\le 86 .
$$

The final counts bound every earlier prefix. The contrast remains
above 240 on X and below $-240$ on Y. A common lapse decreasing
with this reconstruction therefore still predicts
$\rho_X<\rho_Y$. This stability of sign does **not** establish
stationarity. Treating the original donors as retained sources after
clearance, the conversion to lapse and a fixed rate throughout the
last pulse despite the previous 22 releases all remain hypotheses.

Run **python3 -IBS receiver_843.py** here. In the simulator environment
**python -B acquire_843.py** reproduces the acquisition.
