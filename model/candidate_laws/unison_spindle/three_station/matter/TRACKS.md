# Does an electric reading follow the same moving charge?

**Yes, on the long selected tracks.** On the original L3-1804 settlement,
the vacancy visiting 494, 506 and 500 passes through 281 exchanges with
singles. The measured coefficient for its changing electrical contribution
is **1.072 ± 0.060** where tracking predicts one and rest predicts zero.
The three writes containing the [relay](../PLAN.md) alone give
**1.185 ± 0.849**. Those three writes lack the precision to distinguish
the alternatives electrically.

[All tracks and measurements](tracks.json) · [Reader](tracks.py) ·
[Independent check](test_tracks.py) · [Earlier charge test](../../CHARGE_IDENTITY.md)

## 1 · The event one can follow

Use all four complete unpulsed L3 histories of reference law Spindle in
[20261219-settled-v1](../../seal_survey/REPLAY.md). The Spindle manifest
has SHA-256 `92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9`.
The [reader](../../seal_survey/larger.py) verifies the files and checks that
homes 0 and 1279 independently recover the same active records through
their respective sealed deliveries. These are reused settlements. The
controlled branches of the relay supply no field data here.

Follow a load deficit or excess relative to one. At every meeting with a
single, record which home has the same signed discrepancy afterwards.
Keep holds. Stop before any encounter with another discrepancy. Opposite
signs cancel. After a like meeting start two new tracks, with no claim of
identity across that contact. Consent ends the observations. For each sign
select the most moves, breaking ties by earliest start label, then lowest
edge and address. Selection uses only the transaction words. The same rule
maximizing unambiguous closes instead changes one choice, reported below.

On L3-1804 a meeting of vacancies at contact 608 of write 134 leaves
one at 141. Following that one, the observers agree on 103 moves before
the outward transfer from 494, twelve through the return, then **166
more** before consent at write 316. The last home is 1112. In addition
to those 281 moves the track has 263 holds. At closes 198–201 it visits
494, 495, 503, 494. The relay stations need not be the homes at the
closes. No conclusion follows about motion after consent.

Each active label refers to the reporting home's write with reference
modular increment $\pi/(6\log 3)$. Matching labels gives a comparison
of recorded stages. It supplies no common physical time or proper age
of a travelling particle.

## 2a · Two electrical measurements reserved from selection

Use the [central electric balance](../../../unison_loom/BALANCE.md)
of the [same interaction](../../../unison_loom/law.py). Let $D$ sum
signed edges at each home, positive on the lower address. Write $Q_t$
for the vector of loads minus one after write $t$. A transfer contributes
its allocation change. A loop contributes zero divergence. Starting
from the law's zero opening electric field gives the predictions

$$
 E[D C_t]=E[D O_{t+1}]=\Delta_t=Q_t-Q_0 .
$$

Here $C$ is the measured closing and $O$ the average of the two opening
meters. The next opening exists only before consent. This compares
charge **changes**. Dropping the initial stock would predict a different
reading and can even violate the zero sum of a divergence.

Condition on the allocation history. The unpulsed rule uses the sign of
the opening difference in which the common electric contribution cancels.
Under the specified independent Gaussian detector law the opening mean
error is independent of that difference. Each meter has edge variance
three. The two instruments have independent errors, even when they
measure the same predicted signal. This calibration assumes the ideal
arithmetic of the interaction. It supplies no bound on general numerical
or physical systematics.

For a track of sign $q=\pm1$ starting at $a$, let $h_t$ be its home at
the close and $s_t=q(e_{h_t}-e_a)$. Freeze all other changes by assigning
background $b_t=\Delta_t-s_t$. The candidate means are $b_t+\beta s_t$.
Moving, stationary and opposite signed changes correspond respectively
to $\beta=1,0,-1$. The predicted unit coefficient is fixed by the
coupling in the law. Only the reported measurement estimates it.

Solve $DD^Tg_t=s_t$ with one address grounded. This removes the constant
null direction. For either instrument $X$ the covariance-weighted estimate
and its conditional standard error are

$$
 R=\sum_t \|D^Tg_t\|^2,\quad
 \hat\beta=\frac{\sum_t g_t^T(DX_t-b_t)}{R},\quad
 \sigma=\sqrt{3/R}.
$$

Sum over each available instrument and cut once. A return to the starting
home gives zero weight. The release record, endpoints, contact lists and
individual projections are in [the report](tracks.json). The columns in
`events` are write, edge, holder, other home and next holder. In `data`
they are write, home, resistance, projected background, projected closing
and projected next opening.

### What if the stationary profile is unknown?

Keep the other histories fixed. On cuts with both instruments available,
replace $s_t$ by its departure from its own temporal mean and again set
$b_t=\Delta_t-s_t$ with that new contrast. The resulting potentials sum
to zero in time. Any fixed spatial offset drops out, including the choice
of initial reference. Zero now tests **any fixed profile** for this one
contribution. A second control uses the temporally centred first difference
of the original $s_t$, starting at the second cut. Zero tests a profile
that follows the same path one write late, up to an arbitrary constant
offset. One still predicts the actual timing in both controls.

## Results

Errors are conditional standard errors. The last two columns give the
joint distance in standard errors from zero in the corresponding stronger
tests. An ending marked like or opposite is the first ambiguous or
cancelling contact and its write's close is excluded.

| History | Sign | Moves | Closes | End | Moving coefficient | Static | Late |
|---|---|---:|---:|---|---:|---:|---:|
| 1804 | − | 281 | 183 | Consent | 1.072 ± 0.060 | 11.78 | 12.45 |
| 1804 | + | 315 | 200 | Opposite | 1.028 ± 0.064 | 10.47 | 10.14 |
| 2804 | − | 172 | 108 | Consent | 1.094 ± 0.085 | 8.36 | 5.94 |
| 2804 | + | 140 | 98 | Opposite | 1.091 ± 0.097 | 8.07 | 8.20 |
| 3804 | − | 385 | 254 | Opposite | 0.969 ± 0.051 | 11.96 | 10.05 |
| 3804 | + | 292 | 197 | Like | 0.980 ± 0.063 | 11.21 | 9.93 |
| 41004 | − | 309 | 206 | Consent | 0.945 ± 0.063 | 11.56 | 10.93 |
| 41004 | + | 234 | 147 | Opposite | 0.933 ± 0.082 | 8.06 | 8.99 |

For 2804 the longest vacancy by closes instead gives 169 moves,
112 closes and 0.957 ± 0.088, with static and late scores 7.91 and
6.25. The 1804 vacancy's separate closing and opening estimates are
1.016 ± 0.085 and 1.129 ± 0.085. Keeping only the part before write
199 gives 1.030 ± 0.104 combined. Starting again from 494 after the
return gives 1.081 ± 0.087.

These are exploratory comparisons on previously studied records.
We added the free static and lag controls and the split before and after
the relay after the first estimates. Use 4.271 standard errors as a
conservative two-sided threshold, allowing 512 contrasts at 1% within
this analysis. Contributions and controls can reuse the same readings.
Both instruments separately distinguish a stationary contribution on
each primary track. The combined lag test does too. On 2804 the vacancy
closing alone gives 3.30 against the lag, below threshold. On the relay
alone the stronger static and lag comparisons give just 1.24 and 1.16.
The full-track results cannot be assigned to those three writes.

## 2b · What this establishes for a spacetime reading

The two receivers can identify a localized signed change, follow its
ordered contacts and check the corresponding electrical change across
the sphere. This conditions on the other measured charges. Independent
electric localization without those records remains untested. A
description using only the aggregate moving current gives the same
readings. The experiment establishes no unique microscopic label,
rest energy, dispersion, force law, three-dimensional position or
gravity. The final repair law remains open.

## Replay

Set `L3` as in the [archive instructions](../../seal_survey/REPLAY.md).
The first command replaces the result. The second checks every selected
track directly in local slot order and recomputes the electric projections
with a different ground. The last uses only checkout files. Its 1804
transaction check uses the byte-identical transaction stream of the
unmodified local run. Its analogue readings are excluded.

~~~sh
m=model.candidate_laws.unison_spindle.three_station.matter
python -m "$m.tracks" "$L3"
python -m "$m.test_tracks" "$L3"
python -m pytest -q model/candidate_laws/unison_spindle/three_station/matter/test_tracks.py
~~~
