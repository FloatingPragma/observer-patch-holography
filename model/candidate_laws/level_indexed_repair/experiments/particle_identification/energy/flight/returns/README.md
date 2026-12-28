# Can a displaced target change a fixed phase-sensitive detector?

**Yes.** On five of six prepared Level 202 guides, starting with one extra resident at S caused a later probe to send two payments from U back to T instead of one. We used each return to drive the same calibrated receiver mode. A separate observer B could distinguish three spacings of those two returns from the order of ordinary payments on its own clock. The same three readings occurred with S unfunded when independent payers supplied those spacings directly to T. [Resting target and its ternary sign](../../../joint/rest_transfer/README.md) · [Source-off calibration](STANDARDS.md)

## 2a and 2b · What the observers measured

At U's second receipt the full occupied-minus-vacant difference in work and signed inventory is at U. The independent burst from T then probes that preparation. Among 144 trials, T recorded 124 single U returns and 20 doubles. The doubles span one, two or three credits on T's own clock. All 20 occurred after the four-payment probe with S initially occupied. Each of the five responding guides gave doubles for both probe orientations and both receiving priorities. [Bilateral science records](../../../joint/rest_transfer/probe/README.md)

Every receipt at T advances the installed mode by four chamber dwell units. Only an incoming payment from U adds a copy of the same normalized impulse, with fixed amplitude and phase. The resulting power is the squared norm in single-impulse units. T uses its local input words alone. At each threshold T and a separate marker station get four reporting grants apiece, irrespective of the reading. Each pays all three doors once. B observes which of them paid first on its own next two receipts. Trials at different thresholds use fresh copies. These are mounted power comparisons. No packet arrives labelled with a phase or energy.

| U returns at T | Trials | Forecast power | Thresholds B sees exceeded |
| --- | ---: | ---: | --- |
| One | 124 | 1 | None |
| Two, one credit apart | 6 | 3.7698942–3.7698945 | 17/8, 5/2, 13/4 |
| Two, two credits apart | 10 | 3.1325252–3.1325269 | 17/8, 5/2 |
| Two, three credits apart | 4 | 2.2345554–2.2345590 | 17/8 |

The intervals come from the two quadratures previously decoded at [independent observer 2603](../README.md#a-bound-from-both-phase-quadratures). For two impulses separated by d credits the power is \(2+2\operatorname{Re}A(4d)\), with \(A(t)\) the normalized single-impulse response. The finite bound in the [forecast](forecast.py) admits any common positive spectrum consistent with the rounded calibration. The acquisition propagated the installed bound mode. All 720 binary reports agreed with their forecast. Resetting between drives and adding individual powers gives 2 for a double, below every threshold. The 17/8 test was added after the original two thresholds missed the three-credit distinction. [Original and follow-up enrollment](PLAN.md)

**Changing one receiver setting changes the answer at fixed source.** On the first guide, occupying S gives the same two U returns under either priority at T. Reversing only T's intake order changes their dates between (1,3) and (2,3). Every ordinary scientific word outside T stays identical through clearance, as do all funding and contact counts. At 13/4, B reads opposite decisions. The vacant source gives a single U return in both orders and stays below threshold. [Eight local controls](priority.json.gz)

**What carries the distinction?** On two pairs of opposite-sign guides, T's *entire* post-burst word agrees after matching contact roles, including every payer and local credit. Among the twelve equally enrolled occupied four-probe trials per orientation, even the optimal decoder using this complete word identifies the calibrated ternary sign in at most eight. Among the ten doubles it gets at most six, attainable by returning the more frequent sign without reading T. The timing response is repeatable. Its phase accumulation belongs to the receiving instrument. An identification with the electron's rest phase still requires a response to the transported excitation after controlling for those same input times, the reference, and the detector coupling.

Run `python3 -IBS read.py` for the science and local controls and `python3 -IBS standards.py --read` for the source-off standards. Reacquire with `acquire.py`, `acquire.py --fine`, `priority.py` and `standards.py` using the candidate's Python environment. Each native acquisition compares physical collars of widths four and seven. [Reader](read.py) · [Acquisition](acquire.py)
