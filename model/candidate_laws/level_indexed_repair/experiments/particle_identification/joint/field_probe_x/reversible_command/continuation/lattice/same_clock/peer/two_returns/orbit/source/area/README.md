# An order visible in the combined receipts

[Three successive intakes](intake/README.md) exclude a reflection-positive transfer for every nonconstant scalar of the current intake size under this sampling.

**2a · P counts receipts, without naming the payers.** Each branch separately gives the same eight-position cycle when read backwards from a suitable origin. In **136 of 288 releases** P can tell the direction from the combined count. Even when the two directions balance exactly, the pooled records fail a necessary test for a reflection-positive Euclidean description. A classical driven payment cycle explains the observations.

[Forecast and reserved groups](PLAN.md) · [Source preparation](../README.md) · [Independent payment replay](../verify.py)

## P's prediction and measurement

Use both bounded Level 202 placements. P is 662994 or 1728332. Between successive triples of its own issues, P receives one payment from H and at most one each from S and F. Let $S_i,F_i$ be those two bits. P reads the size $N_i=1+S_i+F_i$ at the first issue of the next triple, when the incoming group has closed. Count eight transitions, including the actual ninth reading, and form

$$
A=\#(1\to3)-\#(3\to1).
$$

For example P 662994 reads `22232132` followed by `2` in the `00four` trial at groups 43–51, giving $A=1$. The `00two` trial gives `23222231` followed by `2`, hence $A=-1$. Both have exactly one single, five double and two triple intakes per cycle.

Use the named branches in groups 13–20 for calibration. Slide F forward by b positions so all three S payments coincide with F payments. The other three shifts modulo four each give two coincidences. Given the grants after group 22, the [earlier calibration](../README.md) advances S by $a=n_S+3n_X$ and F by $d=(n_F+3n_Y)/2$. Hence the predicted best shift is $b'=b+a-d$ modulo four.

S never has adjacent ones here and F never has adjacent zeros. Consequently 1→3 occurs exactly when $F_i=0,S_{i+1}=1$. The opposite transition occurs exactly when $S_i=1,F_{i+1}=0$. Summing over a complete cycle gives

$$
A=\sum_i (S_i F_{i+1}-F_i S_{i+1}).
$$

This is twice the signed area traced by the two readings. It equals the coincidence count at shift one minus that at shift three. The later detector uses **only sizes**.

| Predicted best shift | A | Original releases | Slow-branch releases |
|---|---:|---:|---:|
| 1 | +1 | 64 | 4 |
| 3 | −1 | 64 | 4 |
| 0 or 2 | 0 | 128 | 24 |

The forecast gets all **4,608 adjacent pairs** right on groups 43–51 and 51–59. Each release counts once in the table. Ignoring the grants misses the size sequence in 160 releases and A in 144. Reversing the best lag misses A on all 136 directed releases. For even best lags the combined cycles also reverse. The split was fixed before this calculation on existing archives. Their periods and some overlapping measurements were already known.

## Why balancing the directions is insufficient

This further check was devised after the count. Pool all releases equally and use each origin 40–47 once. Each 17-reading path has eight transitions on either side of its central reading. These **2,304** measured paths have precisely the same distribution after shifting origins one group later and under reversal. The check uses actual entries through group 64. These overlapping paths are not independent samples.

Assume reflection fixes each intake size and reverses its order. Reflection positivity requires $\mathbb E[(\theta B)B]\ge0$ for every real statistic B of the centre and future. For instance, a stationary reversible Markov process, even with hidden states and a reflection-even readout, gives a mean square by conditioning on the central state.

Take B to be the sign of A on the next eight transitions, giving zero for a tie. In these books A is always 0 or ±1. The previous eight have the same A, so reading those backwards gives $\theta B=-B$. The measured form is **−17/36**. Any reflection-positive path distribution must therefore differ in total variation by at least **17/72**. The product stays between −1 and 1 on arbitrary paths, so a change of d in total variation can change its expectation by at most 2d.

As a control, draw the two outward portions independently from the same conditional distribution at each central size. The separate portions keep their observed distributions. Their conditional means vanish and the form becomes zero. The measured dependence across the centre matters.

## Could the time between readings rescue a held display?

Suppose P displays each completed intake size until the next update. Give the gaps any positive lengths. In one cycle of length L, choose a starting instant uniformly. For a lag t no greater than the shortest gap including the next interval, only the last t units of each interval can cross an edge. Thus the probability of 1→3 minus that of 3→1 equals $tA/L$. Opposite directions can cancel when pooled.

A second reflection test survives that cancellation. Read the **first four visible changes** after the starting instant, ignoring repeats. Return zero unless the current size is one and no change returns it to one. Otherwise return +1 for a first change to three and −1 for a first change to two.

The test and its backwards version use at most eight groups on each side of any centre from 48 through 55. Their product is −1 precisely at the single intake of a directed cycle and zero everywhere else. Equal group weights give **−17/288**. With a uniform elapsed-time start over those eight intervals, the negative contributions keep positive weight for *every* assignment of positive durations. If all durations are between m and M the form is at most $-17m/(288M)$. No duration has been measured.

## Scope and replay

These are exact statements about the specified record distributions. Treating a finite sample as a draw from a stochastic process would require a sampling model. Reversal that exchanges issues with receipts or changes the observable, another display between contacts, and a transfer that describes only a smaller set of moments are separate proposals. This test does not assign energies or establish a physical clock.

Run `python3 -IBS test_area.py` here. The [reader](read.py) checks the two source archives through settlement, including 5,615,711 delivered payments. The [tests](test_area.py) cover interval overlaps with unequal gaps and the independent conditional control.
