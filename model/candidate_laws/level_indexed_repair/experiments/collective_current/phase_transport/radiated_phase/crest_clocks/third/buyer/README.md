# A third crest pays for a return at the next station

**At the recovered third crest, 62832 can pay 62839, pay 62793 and then pay back 62737, all without a new grant. Holding just 62737's third payout leaves that same return one grant short.** A grant placed directly at 62832 restores the free return. Its other two incoming payments agree across all three tests. The appointments use the two final spacings of the [three-crest experiment](../README.md). The intervention happens after the first two crests have been recorded. [Plan](PLAN.md) · [Native assay books](books.json.gz) · [Receipt reader](read.py)

Start one source tick late. At 62737, receipt 8 from 63112 dates the second crest. Enroll receipt 10 for the gap-two train and receipt 12 for the gap-four train. After the paying turn that closes this intake, ask 62832 to complete three jobs on a copy, adding one fresh grant for each refusal. Each recipient confirms the same payment at its end. Separately price three ready jobs at the original receiver 62737 immediately *before* it pays. The full train, the first two paths, the third path alone and the blank are tested at each setting.

| Radius of prepared traffic | Last gap in receipts | Third far reading | Grants for 62737’s three ready jobs, train / first two paths | Grants for 62832’s three jobs, train / first two paths | Ordinary 62737 payouts between the second and third appointments, train / first two paths |
| ---: | ---: | --- | ---: | ---: | ---: |
| 44 | 2 | Crest | 0 / 1 | 0 / 1 | 6 / 5 |
| 44 | 4 | Trough | 2 / 1 | 2 / 2 | 12 / 12 |
| 52 | 2 | Crest | 0 / 1 | 0 / 1 | 6 / 5 |
| 52 | 4 | Crest | 0 / 1 | 0 / 1 | 12 / 11 |

The interval starts just after 62737's paying turn at receipt 8 and ends just after its paying turn at the third appointment. Each detected third crest adds one available job at 62737 and separately funds one further job at 62832. They are successive uses of the payment. On a copy cap 62737’s next service at two issues, returning its reserved unit to 62737 immediately afterwards. At each successful crest the only missing transfer in the controlled service is **62737→62832**. Both copies at 62832 start their assay by paying 62839 and 62793. Without that transfer, its return to 62737 needs one new grant. At the radius-44 miss the cap changes no transfer. On the blank controls a direct grant at 62832 also lowers the full bill by one; this checks its ability to detect the difference.

At radius 52 doubling the last gap doubles ordinary paying traffic over the interval. The work saved on the third crest stays **one grant** on both spacings. This distinguishes recoverable local work per crest from total work during a longer interval. The last gap is set by the source. A measurement of intrinsic carrier frequency or total radiative energy would require a further calibration. The [original one-crest experiment](../../../payable_work/README.md) established the buyer on an earlier preparation, and a [separate ring experiment](../../../loop_response/README.md) measured the static gains driven by that earlier payment.

If a recovered grant fixes the energy per crest and the gap fixes its frequency on a common uniform pilot, any one value of the action scale predicts energies proportional to 1/2 and 1/4. Relative to the measured unit, the errors are |K/2−1| and |K/4−1|. Their maximum is at least **1/3**, attained at K=8/3. Changing units cannot make these assignments agree at both settings. A photon wave packet can have a carrier frequency independent of how often the source emits packets. The assay measures an incremental purchase and the time between arrivals; a carrier phase and total radiation energy are separate physical readings.

Run `python3 -IBS read.py` to verify the local dates, work purchases and matched interventions. Run `python3 -IB acquire.py` in the law's NumPy environment to reproduce all 32 exposures on the two outer windows/service orders. [Acquisition](acquire.py)

[Timing both incoming crests on a fourth clock](rate/README.md) tests whether an unmeasured change of the local rate could make their intervals equal.
