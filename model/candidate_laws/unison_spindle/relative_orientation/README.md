# What can two loop meters measure without an electric phase reference?

**The direction of a surface loop leaves a reproducible signal beyond an arbitrary central turn.** The forecast clears its threshold on 2,686,608 later loop comparisons in 384 new pairs of settled Level 2 Unison Spindle and Loom histories. The first report is inconclusive. In a separate comparison the two block sizes give a common dimensionless field step of **0.3261 to 0.3532** on the tested branch. Its interpretation as proper time remains open. The final law has not been found.

[Measurement plan](PLAN.md) · [Reserved panel](FRESH.md) · [Step plan](STEP_PLAN.md) · [Derivation](METHOD.md) · [Scores](measured.json)

**[Can the field predict the two hands?](TRANSFER.md)** The midpoint of the field range predicts a weighted count from 58,775 signs per law, including separate comparisons on hands with zero, one and several exchanges. This tests the declared relative rates at the first turn. A flight time remains to be measured.

## 1 · Substrate

Each Level 2 preparation runs to consent on native Unison Spindle and Loom. The two hands turn differently. The opening, transfer and field records match. Count each pair once. Receivers 0 and 319 each receive the complete active record. The observations concern reports ordered at their origins. No common physical date is presumed.

Use two existing panels and one new panel. The existing bookings have been used for other measurements. The orientation score was fixed before measuring it there. The second of those panels was inconclusive. The [fresh plan](FRESH.md) followed both results. A separate [strength comparison](STEP_PLAN.md) was added during generation of the new panel before scoring it. The two questions share observations. The first generation attempt stopped on a check of the seed in the wrong header. We restarted the same list and verified that all seven early exports matched byte for byte. They add no observations.

| Level 2 bookings | Spindle manifest SHA-256 | Loom manifest SHA-256 |
| --- | --- | --- |
| 192 from 1431002 | 066641ef74e0cc766bbdb0205241d22185d8d91809cca4275b5041a7c4836db2 | 7d89746b24cd561b7ac5cec44169467dc378a5b8f0064344e8d7f3ea51ef2989 |
| 64 from 22431002 | 8876e16cd235db218f64656f38a6ee81de7d25a62b3b03887bcf57f50f05b55f | 344376d31e90708983d03cf3778109611b2c293dad413778d6051d4b5f8ee9a7 |
| 384 from 39131002 | 1a5e0ec2d98ac2d2dbb5a99a3c9fa0948eccdb436b28a1a7753dcc9e415c33fa | e5ac34fae10cd36082bbbf5741ffb2ac826a60fd4284d558f7ea13015b748094 |

Seeds advance by 1000 in each row. The first two panels have [canonical file and delivery pins](../separated_charge/measure.py) that ignore optional host diagnostics. The table gives the full digests on this replay. The new panel records only the file hashes and delivery receipts.

## 2a · Orientation

At each ring take the sine of the argument of $a^3 b^2$ using its complex triplet and doublet reports. Traversal reversal changes the sign. Any electric turn of the specified central form cancels exactly, even if it differs for every reading. The detector model predicts the conditional mean of this sine from the measured magnitudes, earlier transfers and first opening contrasts. Neither angle is given to the forecast.

Test the alternative that both underlying trace means could be made real at each reading by some central turn. Require a natural log score of at least $\log(1000)$, approximately 6.908. Reversing the predicted traversal and shifting predictions one ring within each degree must both miss that threshold. Check the native mean separately. Use the first report as one window. The main window pools all later reports through 52 or consent.

| Pairs | Window | Rings | Native | Reversed | Shifted | Mean compatible | Resolved |
| ---: | --- | ---: | ---: | ---: | ---: | --- | --- |
| 192 | first | 31,104 | 1.988 | -2.772 | -0.805 | yes | no |
| 192 | later | 1,337,472 | 13.506 | -38.468 | -20.826 | yes | yes |
| 64 | first | 10,368 | 0.663 | -0.896 | 0.295 | yes | no |
| 64 | later | 431,082 | -0.769 | -7.324 | -2.135 | yes | no |
| 384 | first | 62,208 | -0.510 | -1.055 | -0.794 | yes | no |
| 384 | later | 2,686,608 | 18.845 | -68.497 | -26.392 | yes | yes |

On the new panel the later native score exceeds the threshold, both controls miss it and the weighted forecast passes its calibration check. The shifted mean fails its calibration check in this window. These are aggregate comparisons conditional on the specified detector errors. Adjacent rings can share preparation and field history. The claim concerns a signal in the ensemble and gives no event-by-event sign guarantee.

## 2a · A step from two reports

**The opening comparison alone predicts a change visible in both block sizes.** Keep all 384 new pairs. Use no measured loop to set the initial links. Predict the magnitudes at the next report without giving the reader any transfers, closings or hand signs. In this one transition each transfer contributes only a phase. The [calculation](step.py) uses the product $p=gd$ of the field kick and drift coefficients. Both can vary between candidate descriptions. The test compares the hypothesis of one common product on the panel.

Split by the predicted derivative of squared magnitude at zero before reading the outcomes. Each row gives the mean squared signal with the detector noise removed by [confidence inversion](METHOD.md), then the prediction with no evolution of the magnitudes and the prediction at the declared $p=1/9$. Intervals are rounded outwards.

| Block | Slope | Rings | Signal interval | Zero product | Declared product |
| --- | --- | ---: | ---: | ---: | ---: |
| Triplet | Falling | 1,995 | 0.744–1.797 | 1.073 | 1.136 |
| Triplet | Rising | 60,213 | 5.795–6.073 | 3.766 | 5.869 |
| Doublet | Falling | 17,002 | 0.607–0.948 | 1.140 | 0.884 |
| Doublet | Rising | 45,206 | 2.708–2.968 | 1.615 | 2.766 |

On $[-0.5,0.5]$ the triplet leaves $[0.10639,0.12468]$ and the doublet leaves $[0.10487,0.13489]$ at the tested cell widths. The rising groups alone each leave a second region above 0.29. The falling groups remove those alternatives. Both retain $1/9$. Taking the square root of the common range gives **0.3261 to 0.3532** for the positive dimensionless field step, rounded outwards. The independent computation at five products differed by less than $9\times10^{-14}$ in squared magnitude. The four error allowances total 0.004 under the specified detector law and numerical margins.

Even dropping the common step, at least 22.55% of the rising triplet group and 27.34% of the rising doublet group must change their underlying magnitudes under the [unitary bound](METHOD.md). The falling doublet requires at least 4.80%. These groups can share a corner between blocks. They must not be added as independent events.

## 2b · What the receivers still lack

The readings resolve a finite response of the surface field under a specified preparation. Different kick and drift rates with the same product remain tied in this step test. Farther aliases are possible. A field interval needs a comparison with an independent moving or resting clock before it can stand for proper time. The direction of a surface loop also differs operationally from the side of a reconstructed volume on which a detector lies. No particle, mass, gravitational redshift or elapsed time in seconds is inferred. OPH-09 and OPH-11 remain open.

## Replay

The first two panels reuse the [separation bookings](../separated_charge/README.md#replay) and [the 64 additional pairs](../separated_charge/CONFIRM.md). Their [reader](orientation.py) uses the file and receiver checks from that experiment. Set L2 and CONFIRM to their directories. The two measurements use the same matched histories as those tests. No additional confirmation is attributed to the second receiver.

Use [Collider b07fd7d13](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72) with Node 22.14 or later and the OPH model environment. Set COLLIDER to that checkout and REPEAT to a new directory. The [generator](panel.py) runs each law to settlement. The [check](replay.py) reloads both deliveries, compares the full ordinary records and requires the [two](orientation.py) [calculations](independent.py) to agree. The score named energy in the receipt is the sum of squared forecasts. It is a statistical weight.

~~~sh
module=model.candidate_laws.unison_spindle.relative_orientation
python -B -m "$module.orientation" "$L2"
python -B -m "$module.orientation" "$CONFIRM" --confirmation
python -B -m "$module.panel" "$REPEAT" "$COLLIDER"
python -B -m "$module.replay" "$REPEAT"
python -B -m "$module.transfer" "$REPEAT"
python -B -m pytest -q model/candidate_laws/unison_spindle/relative_orientation
~~~
