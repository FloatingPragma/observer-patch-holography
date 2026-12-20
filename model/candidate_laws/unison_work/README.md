# Can an electric energy change predict a crossing?

Unison Work tests a different ordering of the same operations as
[Crossing](../unison_crossing/README.md). With ordinary pulse magnitudes,
434 of 512 negative carriers reach the last detector on a prescribed
seven-transfer route. Removing the prescribed route reveals losses
on both tested sphere sizes. The final law remains open.

## 1 · Substrate

Apply the local pulse before the first half exchange on a moving spare.
Keep the free turn on holds only. Put the existing extra electric phase
between the two halves on this link. Other contacts retain the
[Induction rule](../unison_induction/LAW.md). This introduces no rate
or calibrated pulse setting.

Let $s=+1$ denote a crossing from the lower home and $s=-1$ its
reverse. The incoming extra flux is $j$, the possible outgoing value
is $j'=j-sq$ and $c$ is the classical central field after the load
gain and loop force. On an allowed pair let $u,v$ be the incoming
and outgoing transport characters in the forward orientation.
For $H=1/3$ they obey $v/u=\exp(iqHc)$. With
$D_{jj}=\exp(iHj^2/2)$ the exchange is $B(v)DB(u)$.
The [executable gate](law.py) removes the outgoing diagonal factor
because the common close applies it once. The two paths to the other
home differ in phase by

$$
H\Delta K,\qquad
\Delta K=\frac{(c+j')^2-(c+j)^2}{2}
        =-sq(c+j)+q^2/2
$$

up to sign. Their equal amplitudes give crossing probability
$\cos^2(\Delta K/6)$. A missing partner outside the three flux levels
blocks the crossing. [The direct matrix test](test_work.py) covers
both columns, all three charges and every admissible flux pair.

The energy difference here concerns one central term. No measured
reservoir supplies the opposite energy, and no clock or recoil
measurement converts it to a mechanical mass.

## 2a · Observer measurements and effective quantum fields

Use the [seven-crossing apparatus](../unison_crossing/README.md#does-the-same-excitation-survive-repeated-transfers)
with its prescribed polarity and ordinary magnitudes. Use no pulse
calibration. Before each attempted transfer the surviving alternative
has $j=0$ on outward legs and $j=-q$ on returns. The field predictor
uses the opening comparisons and the prescribed gains, checked against
the records. Score attempts only up to the first deposit. No source
replaces a loss.

| Charge | Launches | First advance | All seven | Log advantage over omitting the extra flux energy |
|---|---:|---:|---:|---:|
| −1 | 512 | 505 | 434 | 70.32 |
| +1 | 512 | 469 | 370 | 81.40 |

The rival uses $\cos^2(c/6)$, omitting the difference of the two
$j^2/2$ terms. Likelihoods use natural logs. The largest absolute
standardized difference between a step count and its conditional
prediction was 2.44 or less. The signs use matched noise, so their
scores cannot be combined as independent evidence.

## 2b · Emergent consensus universe

### Remove the routing apparatus

Prepare a double at home 0, vacancy at 11 and a single elsewhere.
Leave ballots, visits and offers to the law. Homes 0, 6 and 11
receive the records. At the unique strict encounter, the two halves
of the word identify the home that held the double. Withhold the
capture signs. A match requires a deposit at that home on that
report. The end home can be the launch home. The last two columns
restrict the comparison to different addresses.

| Law and line | Level 0 matches | Level 1 matches | Level 0 different | Level 1 different |
|---|---:|---:|---:|---:|
| Work, negative | 181 / 256 | 24 / 64 | 170 / 241 | 23 / 63 |
| Work, positive | 153 / 256 | 19 / 64 | 144 / 241 | 18 / 63 |
| Work, neutral | 256 / 256 | 64 / 64 | 241 / 241 | 63 / 63 |
| Crossing, negative | 28 / 256 | 6 / 64 | 21 / 241 | 5 / 63 |
| Induction, negative | 209 / 256 | 31 / 64 | 197 / 241 | 30 / 63 |

Each control runs its own law on the same initial bookings. Captures
can alter later appointments. In Work the negative line loses 69
carriers early on Level 0 and 40 on Level 1. Six more Level 0
carriers finish at another address on the final report. The
neutral line has neither a flux limit nor a field detuning in this
experiment. The simpler Induction control wins more terminal matches
than either charged Work line.

### Why does Induction miss a terminal home?

With a single vacancy and double, no like pair can split the slot.
Until the first blocked transfer, Induction follows the double by
construction. [Counting the directed crossings](../unison_induction/capacity.py)
predicts the first attempt to leave the allowed flux range, using
no electric or capture answers. If there is no such attempt it
predicts the terminal home. When a block leaves the carrier on a
changed single at the end of the report, it predicts capture there.

On these bookings the first block accounts for every Induction miss.
There were 47 blocks on Level 0 and 33 on Level 1. All 80 carriers
were captured at the first blocked address on that report. The other
240 matched the terminal home. This analysis followed the observation
of the losses. The first blocked home need not stay single in a
general preparation.

A terminal match tests the record of a transfer. A label that simply
follows the double could also match every terminal address. These
counts give no independent position in a reconstructed volume,
persistence of a species or proper time.

## Replay

Use the [Collider checkout and Python environment](../unison_induction/README.md#replay).
The [release](release.py) lists the bookings, runs all three laws,
checks both service orders and saves every settlement.

```sh
python -m model.candidate_laws.unison_work.release "$LDC" work 5
python -m pytest -q model/candidate_laws/unison_work
```

The local archive of 2,624 settlements with NumPy 2.3.5 has manifest
SHA-256 `45f39efc20fe174614c8399fb7a6ba20a7d9fc785e840272966fd7fce6308625`.
The first-block analysis reads those same packets. Archive timestamps
and numerical libraries can change the manifest on replay.
