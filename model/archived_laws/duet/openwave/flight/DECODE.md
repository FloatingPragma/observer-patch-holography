# Three rates at one home predict the result at a fourth setting

**Home 4 only needs to record whether its very first ready tick
adds two halves to its reserve.** In three settings on identically
prepared copies, those probabilities determine all three coordinates
of the incoming upper hand. The setting changes the approach before
cancellation. Every subsequent proposal is free.

[Decoder](decode.py) · [Predictions](decode.json) · [Independent
bounds](LOCAL.md) · [Which group wins?](RACE.md)

## 2a · What the observer uses

Use the [funded panels](FUNDED.md), with the option to
[keep all earlier waits and detector outcomes](RETRY.md).
Home 4 receives no question during either preparation. It can use
its first ready tick since the opening, with no message from the
meeting, partner clock or readout at 3. A gain of one half, a
quiet tick or a payment to anyone else scores zero. Cases in
which face 7 paid earlier also score zero. No selection on how
quickly 4 was approached is needed.

With no extra half the two conditional hit probabilities at that
tick are .02292399659730 and .02137287745411. These values
come from [summing every history](RACE.md) given tag 4 or either
of tags 0 and 3 at home 3. Their ordering also follows from
[bounds on the first payment](LOCAL.md) alone. In particular
the distinction survives if no one tells 4 the tag. Choosing
opposite real superpositions at 0, with equal initial populations,
changes the hit rate on panel 01 by .00050656.

## Recover the vector

A calibration uses two sharp upper rays and the two equal
superpositions with relative multipliers $1,i$. Take the average
of the sharp rates as the offset. Subtract the offset from the
first sharp rate and both superposition rates to obtain a row of
the response. All reference values are calculated probabilities.
Fit **only** the input vector from the three unknown-input rates
on 00, 01, 11. Use that vector and reference measurements on
10 to predict the fourth setting, including two changes of
instrument.

For the input $(e_3+(3+4i)e_4/5)/\sqrt2$, the three rates are
.022200235, .022405015 and .022013223. They recover
$(0,.6,.8)$ in the [specified coordinates](FUNDED.md).

| Panel 10 observable | Extra half | Prediction | Free calculation |
|---|---|---:|---:|
| Two halves at 4's first tick | None | .021818809 | .021818809 |
| Two halves at 4's first question | At 4 | .020701792 | .020701792 |
| Face 7 pays before face 0 | At 8 | .492805981 | .492805981 |

All fifteen predictions on [five inputs](decode.json) agree
within numerical precision. They test consistency under the
stated calibration. They share the same two conditional rates per
instrument. A binary record at the meeting explains them all.
One panel on its own gives only one projection.

The smallest singular value of the calibrated three-row response
is .00027072. With calibration fixed and absolute probability
errors bounded by $\epsilon$ the recovered vector error is at
most $\sqrt3\,\epsilon/.0002707$. The three predicted probabilities
in the table have errors at most $2.861\epsilon$, $2.721\epsilon$
and $.042\epsilon$. These bounds exclude calibration error.
At a .022 hit rate even one million independent copies give
a sample mean standard deviation of about .000147. The table
reports model calculations, without a claim of that experimental
precision.

## 2b · What remains open

Home 4 belongs to a group that can pay and the launch panels
supply the analysis settings. No travel time from the meeting
to an independent station has been established. For OW-06 an
internal orientation still needs a physical rotation and angular
momentum calibration. For OW-08 and OW-29 a coherent outgoing
field and its measured propagation remain open. These results
make no change to the local grades.

~~~sh
python -B -m model.candidate_laws.duet.openwave.flight.decode
~~~
