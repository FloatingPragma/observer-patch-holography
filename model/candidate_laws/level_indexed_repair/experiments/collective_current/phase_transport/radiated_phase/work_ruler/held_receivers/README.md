# Five observers follow one released pulse

Observer 63159 saw the predicted positive and negative readings on its eighth
and ninth local clock receipts. The farther observer 63161 saw zero on its
tenth and eleventh. On a second, wider preparation it recorded the predicted
pair at exactly those receipts. The four payments that launched the disturbance
and the five detectors remained the same. [First forecast](PLAN.md) ·
[Wider preparation forecast](WIDER_PLAN.md)

| Receiver | Own clock mark for the forecast crest | Radius 44, crest and next intake | Radius 64, crest and next intake |
| --- | ---: | ---: | ---: |
| 64157 | 2 | +1, −1 | +1, −1 |
| 62751 | 4 | +1, −1 | +1, −1 |
| 62737 | 6 | +1, −1 | +1, −1 |
| 63159 | 8 | +1, −1 | +1, −1 |
| 63161 | 10 | 0, 0 | +1, −1 |

**What each observer measured (2a).** A receipt from a fixed neighbouring
payer marks the observer's clock. Its next outgoing payment closes the intake.
The reported value counts how many of the other two doors supplied a receipt
in that intake, minus one. Every scored intake contains one clock receipt.
Until the first listed crest all earlier readings were zero. The blank and
either source arm alone gave zero through the two listed receipts; reversing
the two arms preserved the complete receiver and neighbouring payer books.
The cold reader pairs signed entries at both ends of every buyer's door.
On each preparation, every observer and adjacent payer has the same final
six door counts on all five arms. Only the order of the receipts and issues
distinguishes a detected pulse from its blank.
[Original readings](science.json.gz) · [Wider readings](wider.json.gz)

**A positive control at the distant receiver.** At radius 44 the joint launch
at 65180 and the blank gave 63161 identical complete journals, all 1,262
entries. Moving the same launch to 63224 returned +1,−1 on 63161's *second
and third* clock receipts. The blank and both one-arm controls again gave zero.
This check was chosen after the original null. Widening the preparation
restored the more distant reading with the launch still at 65180. Both radii
refer to the extent of the prepared stripes in contacts on the graph, not a
distance inferred from the arrival times. [Local control](local.json.gz)

**Can the same five observers use their work bills as distances? (2b).**
After all five books closed, on each of two preparations each receiver bought
96 or 192 extra units on a separate copy. The zero-grant run supplies the
common prefix. Let $C_{ij}$ be the additional issues that observer $i$ pays
after observer $j$ buys $N$ units. The [existing work
ruler](../README.md) assigns the squared price
$D_{ij}=(C_{ii}+C_{jj}-C_{ij}-C_{ji})/(3N)$.
The science books through the forecast windows match the purchase copies
byte for byte. No sale or blank issues a payment across the artificial survey
boundary at 150 contacts for the narrow preparation or 220 for the wider one.
[Narrow survey](work.json.gz) · [Wide survey](wide_work.json.gz)

On the radius-64 preparation, at 192 grants the squared price numerators
are below. All entries have denominator 576, in squared work units.

| Receiver | 64157 | 62751 | 62737 | 63159 | 63161 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64157 | 0 | 754 | 971 | 1090 | 1178 |
| 62751 | 754 | 0 | 754 | 964 | 1091 |
| 62737 | 971 | 754 | 0 | 752 | 967 |
| 63159 | 1090 | 964 | 752 | 0 | 754 |
| 63161 | 1178 | 1091 | 967 | 754 | 0 |

All four measured price tables rule out the same interpretation. If the five
stations admitted positions with exactly these squared distances in flat
three-dimensional space, their four displacement vectors from 64157 would
have a singular Gram matrix $G_{ij}=(D_{0i}+D_{0j}-D_{ij})/2$. Exact
elimination gives four positive pivots at *both* doses on *both* preparations.
At 192 grants on the wider preparation, any such fit must change at least
one squared price by **0.08065** units. Changing the dose from 96 to 192
changed the ten individual prices there by at most **5/576 ≈ 0.00868**.
The original narrower preparation gives the corresponding bounds 0.08036 and
5/288. For the first bound, changing every squared distance by at most
$e$ gives $\|\delta G\|_\infty\le 11e/2$. Singularity requires
$\|G^{-1}\|_\infty\,11e/2\ge1$. The reader evaluates the inverse and
this bound in rational arithmetic. These finite results test the proposed
work-to-distance conversion under flat Euclidean geometry. Other ruler
conversions and curved reconstructions remain possible.

**OpenWave scope.** OW-29 gains a held arrival and a controlled loss and
recovery of its range. OW-30 gains a farther measurement of the same freely
travelling signature. These are receiver ordinals on a deliberately prepared
medium. An independent equality of clock periods, identification of transverse
electric and magnetic responses, a limiting speed, and a freely selected
matter wavelength and rest energy are still open. The independent slow
clock comparison in PR 1461 concerns the receipts at a different source and
cannot date this experiment. [Clock comparison](../../crest_clocks/third/on_ticket/outside/arms/survey/TRANSFER.md)

From this directory:

```sh
python3 -IBS read.py
python3 -IB acquire.py
python3 -IB acquire.py --wider
python3 -IB acquire.py --local
python3 -IB acquire.py --work
python3 -IB acquire.py --wide-work
```

## A prospective work calibration for ten receiver comparisons

On a new **56-contact** preparation both launch orders produced the forecast
crests on the five observers’ own marks **2, 4, 6, 8 and 10**. Each had a
trough on its next mark. The blank and either arm alone gave zero on all
**105** scored intakes across the fifteen control books. All five receivers
closed their windows. [Forecast frozen before acquisition](MARKS_PLAN.md) ·
[Observer and purchase books](marks.json.gz)

At 192 grants, three fixed cuts on the ten pair prices predicted **all ten
differences between the two crest ordinals**. The calibration used only six
detected pairs among the first four observers on width 44 at 96 grants.
There was no detected four-step pair on that preparation. The last cut
extrapolates the last gap between measured classes. A width-64 check was
retrospective; the cuts and extrapolation were public before width 56.

| Predicted difference in local mark counts | Price numerator, denominator 576 | Pairs observed |
| ---: | --- | ---: |
| 2 | 749, 750, 752, 756 | 4/4 |
| 4 | 963, 967, 970 | 3/3 |
| 6 | 1085, 1093 | 2/2 |
| 8 | 1175 | 1/1 |

The cuts in these numerators were **857, 1025 and 1147**. The nearest
held price cleared its cut by 28/576. Each of the five buyers funded a
separate continuation after clearance; no payment reached the artificial
survey rim. The ten comparisons share five receiver marks and five grant
experiments. They establish a portable empirical conversion from work
to a difference in receipt ordinals for this launched disturbance. This
conversion supplies no clock rate, elapsed time or physical distance
between stations. [Cold reader and native acquisition](marks.py)

```sh
python3 -IBS marks.py
python3 -IB marks.py --native
```
