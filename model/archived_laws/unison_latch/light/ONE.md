# One receiver, one history, no paired experiment

**Observer 8 can reconstruct every closing reading at its 8–18
detector from other entries in the same delivered history.** The
[angular travel times](README.md) select which offers and transfers
to retain. The specified field response supplies the values.
Dropping one layer of the incoming records misses every target.

[Plan](ONE_PLAN.md) · [Reader](ordinary.py) · [All 140 comparisons](ordinary.json) ·
[Original settlement receipts](../fit.json.gz) · [Records](../fit.npz)

## 2a · Which readings did 8 use?

Take each ordinary Latch sphere separately. All twenty receivers
have checked the same active tape. At contact 8–18 on active
write $w$, hide every closing value, every loop report and every hand
sign from the reader. Retain 8's current opening pair and the signed
load gain in its own comparison. No other opening after write one is
needed. The current gain is a measured input. This calculation does
not predict whether a transfer will occur.

Let $b_j$ be the predicted number of periods from contact $j$ to the
detector, with $b_{23}=0$. On each individual target keep

* first offers at contacts with $b_j\le w$,
* recorded gains on write $i$ at contacts with $b_j\le w-i$.

The [conditional calculation](ordinary.py) recovers the entrance
turns from the offers, applies the loop force and drift to those
recorded gains and computes the outgoing residual from the local
opening. The last operation gives the predicted close. No simulation
seed, private link, generator call or data from a different sphere
enters the calculation. Zeros for omitted gains and identity links
for omitted openings are arbitrary extensions. A test changes all
excluded data to invalid values and requires the prediction to
stay unchanged.

| Active write on 202612769 | Recorded at 8 | Chart and field response | Drop last layer |
| --- | ---: | ---: | ---: |
| 1 | 0.891097 | 0.891097 | 0.699296 |
| 2 | −0.186588 | −0.186588 | −0.333398 |
| 3 | −2.416883 | −2.416883 | −2.546798 |
| 23 | 1.404874 | 1.404874 | 1.410338 |

The instrument's period is the origin write, conditionally
$\pi/(6\log3)$ in modular units. All 23 readings agree on this start.
On 32 ordinary starts, including the two with immediate consent,
all 140 comparisons agree at absolute tolerance $10^{-9}$.
The largest difference is below $10^{-12}$. Removing the outer
layer means retaining strictly earlier arrivals for every off-site
input. Even the smallest error then exceeds $3\times10^{-5}$.
Keeping only the detector's own inputs misses all 140 as well.
These figures describe arithmetic reconstruction on previously
examined records. They are not sampling uncertainties.

## 2b · What this tests about the geometry

The receiver works **after delivery**. Some comparison records
arrive by journal copies after the target was written. The result
therefore establishes a conditional relation among the observer's
recorded measurements. It does not establish online forecasting
before the close, or signal speed from packet delivery.

The chart supplies the support of the response. The known discrete
gauge update supplies its amplitude. The matched experiments in the
[companion test](README.md) change the inputs and check the front.
The entire support is also recovered on the round two-sphere and by
one step per pentagonal loop. The amplitude test cannot distinguish
those three readings. Inferring a continuum field equation for the
amplitudes and a source of gravity from this agreement remains open.

Run from the repository root with
`python -m model.candidate_laws.unison_latch.light.ordinary`.
