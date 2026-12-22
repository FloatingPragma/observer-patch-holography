# Fourth phase forecast

After the [108 training runs](scan_receipts.json), before acquiring
the fourth phase in either setting. The earlier four-phase experiment
already tested signs in the original setting. Its plus sign at the
fourth phase did not determine a threshold.

From the three brackets in each setting compute $P_3=P_0+P_2-P_1$.
Before the $3\times10^{-9}$ total endpoint pad the forecasts are

| Terminal setting | Lower | Upper |
|---|---:|---:|
| Original | 0.4822196960449219 | 0.48223114013671875 |
| Added 3π/2 | 0.4345817565917969 | 0.43459320068359375 |

The calibrated three-period model predicts 0.48222880325 and
0.43458747961. The [2.9-period alternative](../ambiguity.json)
fits every phase of the original setting. It predicts at least
0.457012 on the changed setting. Require each measured fourth
bracket to overlap the corresponding sinusoid prediction and
contain the three-period prediction up to the declared tolerance.
When using all three training phases in both settings, the
shifted fourth reading also serves as a check of the sinusoid.
