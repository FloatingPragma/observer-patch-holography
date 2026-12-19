# Can one ordinary settlement teach home 0 to recognize a reply?

**2a · Signal identification.** Yes, on five placements and ten
message histories of Unison Arc, the reference law. Each of four
separate calibrations works. With just the first 24 readings each
gives a false reply when the relay is disabled. The final law has
not been found.

[Reader](single.py) · [Results and commitments](single.json) ·
[Controls](test_single.py) · [Paired calculation](RANGING.md)

## What the two homes exchange

On level 3, homes 0 and 1279 check the two delivered copies of one
[complete pulse history](FLIGHT.md#replay). Use only addresses, rates
and the recorded launch. Divide the rates by that amplitude and fit
the [local second differences](IMPULSE.md) through settlement. Retain
the assumption that equivalent contacts have the same coefficients.
Fit the two directions separately and use their symmetric average
for prediction. Repeating the first sample in place of its unknown
predecessor is a fitting convention. Initial motion, transfers and
meter errors remain in the residuals. The fitted coefficients serve
as predictors. The calibration uses neither a quiet copy with the same
disturbances nor a supplied map of angles.

| Seed | Active writes | False crest with 24 writes | Extra detections without filtering |
| ---: | ---: | ---: | ---: |
| 1804 | 220 | 96 | 444 |
| 2804 | 98 | 146 | 0 |
| 3804 | 167 | 149 | 428 |
| 41004 | 388 | 107 | 401 |

Each row uses one launch alone. The last column uses the full
calibration and counts extras at home 15 on booking 9804. All other
bookings and home 0 give no extras there. The histories are public.
These comparisons check the reader retrospectively.

## How early is a location reliable?

On the [placement records](../../CRESTS.md) from seed 4804, home 0
uses only its own rates at 166 and 163 and its own launches. Apply
the [crest rule and search](RANGING.md#search-without-a-list-of-relay-stations)
unchanged. For each of the four full fits the silent and disabled
controls stay silent. The five crests occur at 86, 94, 104, 112 and
120. Search all 1,920 edges, elapsed openings and real amplitudes.
At confirmation and again 31 readings later, every fit recovers the
signed edge and launch reported by the relay. The other station's
report enters only in the comparison. Two homes share each edge.

The weakest early decision is fragile. For relay 445 with calibration
3804 the guaranteed radius in the two cleaned traces is only 0.00778.
At the later cut every radius exceeds 5,811 and every relative error
on the remaining waveform is below 0.70%. These radii hold for the
fixed dictionary and cut. They cover neither calibration changes nor
a change of crest.

## How to read repeated launches

On the [message histories](RANGING.md) home 0 listens at 166 and
163 and home 15 at 415 and 408. Each knows its own outgoing impulses,
the two permitted strengths and the antenna assignments. Each must
find the other station's impulses without their dates. Keep every
stop, even before the first message. Use the original deliveries in
the active and muted examples and the eight committed extracts.

Errors left by subtracting an estimated impulse response can persist
for hundreds of samples. Filter both local rates and both impulse
responses with the same causal polynomial in the lag $L$,

$$
 P(L)=1-(2-\lambda_{\max}/2)L+L^2,
$$

where $\lambda_{\max}$ is the largest eigenvalue of the fitted
symmetric response. For a sinusoid with
$\lambda=4\sin^2(\omega/2)$ the gain is
$|\lambda_{\max}/2-\lambda|$. On $[0,\lambda_{\max}]$ its maximum
is below 0.764 for every fit. Equal errors at the endpoints minimize
that maximum among filters $1-bL+L^2$. This gives no pointwise
bound for a mixture of errors or a transient at the start.

The leading coefficient is one. The two initial zero lags, the first
nonzero response and the decision delay remain unchanged. The same
half-amplitude test therefore applies to the **filtered** discrepancy
at each decision. The last two openings stay unresolved. All four
fits recover the 26 detectable outward impulses and 24 replies with
no extras. The largest discrepancies are below 475 at home 0 and
196 at home 15, with respective thresholds above 20,905 and 326.
The muted last reply stays absent.

**2b · Clock comparison.** Date each event from the original,
unfiltered local mean with the four-reading pilot rule. Every
detectable message and recorded launch agrees with the pilot age
checked afterwards. In the placement test the sender reads 77 at
launch. The intervals to relay launch and from there to confirmation
agree at 5, 9, 14, 18 and 22 for homes 15, 62, 52, 432 and 445.
The stations share a pilot. This establishes timing in its units
on these records. Independent proper clocks and depth remain open.

## Replay

Use the [pulse archive](FLIGHT.md#replay) and the committed message
extracts. Run from the repository root.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p.single" ROOT single.json
~~~
