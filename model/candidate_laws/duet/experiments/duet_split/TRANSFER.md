# Can another route use the first clock calibration?

**On Duet Split the payment counts predict a change of movement at
a new receiver.** Put the two ports in reverse order and use three
new delays. For launches giving zero to the first collector, the
forecast for delay 36 is .682 and for 68 it is .296. Home 7 accepts
187 of 260 and 59 of 262 respectively. The second rate is the
largest discrepancy in this test. The final law remains open.

[First route](README.md) · [Clock reader](phase.py) · [Frozen predictions](forecast.json)
· [New tapes](other.gz) · [Scoring](transfer.py) · [Numbers](validation.json)

## 2a · Recover the rotation without supplying its speed

Use only the original full-price launches and the extra delay.
Keep the calibrated axes and the readiness form. Hide the numerical
phase step, the absolute score of the upper clock and the damping
rate. The [first analysis](README.md#how-well-does-the-clock-explain-the-work)
used the given readiness settings. This second reader was built
after examining that experiment.

At home 4 measure the ready fractions $g_n,u_n$ for ground and upper
hands after collecting $n$ halves. For a first receipt $n$ on the
0–6–15 route, the excited ready rate at 6 is estimated by $g_{2-n}$.
The ground rate is smaller by the factor $t=g_2/g_0=.93725$.
This uses the one-unit score gap and the exponential dependence on
reserve. Both comparisons use rates from the eight-half panel.

Condition on a second move. Divide the two amplitude weights by
the excited ready amplitude, leaving $\sqrt t,1$. For each of the
three payment outcomes form $x,y$ with those weights as in the
[first calculation](README.md#why-these-payments-read-a-phase).
With $b_k=|x_k|^2+|y_k|^2$ and $c_k=2x_k\bar y_k$, the conditional
payment fractions satisfy

$$
p_k \sum_j b_j-b_k=\operatorname{Re}(c_k Z_D).
$$

For first receipts zero and two, the real and imaginary columns
are independent. Solve for $Z_D$ and average the two estimates.
In the model this is a positive amplitude times $e^{i(D+1)\omega}$,
even when the two amplitudes differ. Sampling can give estimates
outside the unit circle. Keep them. On a grid of 65,536 steps
around a turn, maximize
$\sum_D\operatorname{Re}[Z_D e^{-i(D+1)\omega}]$.
The result is **.06213 radians per local ready answer**. This
estimate uses no fitted damping curve. The confidence interval
of the first method applies to its specified filters only.

## 2a · Test at a fresh home

Freeze the predictions before generating the new records. Use
[the same bookings](release.py) with these substitutions.

| Role | First route | New route |
| --- | --- | --- |
| Sign route | 0–6–15 | 0–4–7 |
| Port order | 0 then 5 | 5 then 0 |
| First collector | 4 | 6 |
| Empty clock offers from | 3 | 16 |
| Second collector and sender of empty delay offers | 16 | 3 |

At the new second target use seven halves. Use $u_1$ from the
original clock calibration for its readiness, the two estimated
rates above for the carrier, and the recovered rotation. Compute
the attenuation from those rates by the waiting sum. Use the
new sequence of axes in the payment formula. Score every move
request once. Any wait or budget refusal counts as no move.
Do not use the subsequent collection to predict acceptance.

| First receipt | Delay 7 | Delay 36 | Delay 68 |
| --- | --- | --- | --- |
| 0 | .472 · 113/242 | .682 · 187/260 | .296 · 59/262 |
| 1 | .326 · 41/124 | .218 · 29/126 | .592 · 70/122 |
| 2 | .702 · 202/274 | .591 · 160/254 | .611 · 157/256 |

Each cell gives the fixed forecast and observed moves per start.
The total binary log likelihood exceeds that of the best fixed rates
by first receipt and sign by 78.92. Keeping the original port order
loses 293.49. For either fixed competing predictor the likelihood
ratio has expectation at most one under that competitor, conditional
on the first receipts. Using the best constant in each group can
only increase the denominator against any member of that family.

The largest deviation is .225 observed against .296 forecast.
The smallest two-sided exact binomial tail among the nine cells
is .0121. It exceeds .05/9. This is a calibration diagnostic on
the fixed forecasts. The two likelihood comparisons alone cannot
verify each probability. On the largest discrepancy a separate
[five-level calculation](test_split.py) with the actual settings
gives .29026. Restoring the specified rates therefore accounts
for only .00582 of the gap. The residual is left in the table.

## 2b · What transfers?

The reader predicts the response of different homes, selected by
the same apparatus. The port order matters. Reversing the order
of these hardware comparisons supplies neither a reversal of
physical momentum nor a measured velocity. The [work limit](LIMIT.md)
and the neutral-clock alternative still apply.

Use seeds [202612218,4,i] with 640 starts at each delay in table
order and consecutive indices 0 through 1919. The uncompressed
JSON SHA-256 is
`1a0fbcd45b59646f56902e87a6e2cdb3633732ca309d2529b0c7edd2b17dcdb6`.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_split.release 6 --other
python -B -m model.candidate_laws.duet.experiments.duet_split.transfer
~~~
