# Can one pair of observers transfer its clock calibration to a third?

**Yes for receipts from the designated clock payers.** Two measured rate ratios on each of three marker triangles correctly predicted the third ratio and the previously registered marked travel durations. All 96 withheld signal windows passed across three source preparations, both directions and a change to the mirror's waiting time. Counting every receipt on the observers' clocks gives different answers.

## Calibrate from a delayed reply

The experiment used the same nine transverse contact routes as the [first two-clock survey](../README.md). For every return, the caller measured C from its tagged launch to the corresponding tagged reply; the mirror measured M from its receipt of the request to its reply. Both observers counted two sets of events within the same local intervals: payments specifically from their named clock payer, and *all* receipts. No common clock origin was required.

The laboratory deliberately funded and offered the different clock payers one, two or three full turns per eligible visit according to the family of their endpoint. The native contact to the named endpoint receives one payment per full turn. A second shot kept the same directed tickets and delayed the mirror until at least five *actual* payments from its named clock payer. The increase ΔC divided by ΔM measures the caller-to-mirror rate ratio when both count only these marked payments.

On grant 9, each shell supplied two training pairs, with family 0 calling 1 and family 1 calling 2. Their measured ratios normalized to rates 1, 2 and 3 on every shell. We froze those calibrations from the twelve training shots before acquiring the 96 withheld windows. The nine forward marked durations from the earlier equal-gain programme provided [independent numerical predictions](prior-durations.json). [Prospective plan](PLAN.md) · [Training tickets](training.json.gz) · [Frozen rates](frozen.json)

## An actual clock comparison

At contact depth 3, observer 19 called 29 on the withheld third edge. With an immediate reply, 19 counted 12 clock-payer receipts and 29 counted zero during turnaround. With the hold, the same counts became 14 and 6. The mirror's payer sends its marks in groups of three, so 29 overshot the five-mark threshold by one. The learned rates predict the measured ratio 2/6. With 29 calling 19 the extra payments were 15 and 5, giving the reciprocal ratio. On all three source preparations both directions gave the same corrected marked duration, 12.

| Contact depth | Family 0–1 | Family 0–2 | Family 1–2 |
|---|---:|---:|---:|
| 3 | 8 | 12 | 8 |
| 4 | 12 | 10 | 8 |
| 5 | 12 | 10 | 10 |

Entries are caller marks divided by the caller's measured gain minus mirror marks divided by the mirror's gain. The units are normalized to family 0. The same number was predicted from the earlier programme and recovered on the new immediate, delayed and reversed shots. It also equals the registered number of contact links along each one-way route.

**Why the mark selection matters.** On the 19–29 link, using all local receipts with the same learned rates gives 14 for 19 calling and 38/3 for 29 calling. Every withheld full-credit interval differs from the marked prediction. Subtracting the required final reply resolves 44 of the 96 differences. The other 52 caller windows include either one extra side receipt (42 windows) or two (10 windows). At depth 5, observer 1 calling 65 gives a full-credit result of 15, 14 or 15 according to which of 9, 4 or 6 was funded, while the marked result remains 12 in all three cases.

The observers have a transferable calibration for selectively counted payments under this fast, addressed relay programme. Its fixed service, routes, budgets and clock-payer cadences supply a competing explanation for every apparent distance. A freely travelling signal, proper time, physical length and the entropy–area response are separate hypotheses.

## Replay

Run `python3 -ISB read.py --freeze` to check the calibration using the training receipts alone. Run `python3 -ISB read.py` to score the [withheld tickets](withheld.json.gz) and reproduce the [local clock readings](readings.json.gz). Run `python3 -IB acquire.py` to regenerate the twelve training and 96 withheld complete native books byte for byte. It checks the frozen calibration before mounting the withheld shots.
