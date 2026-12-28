# Observer 47 reads four clearings without receiving the answer

On bounded Level 202 opening 1502, observer 47 paid for 64 ordinary unsteered probes after four source clearings. Two observers, 13 and 51, could identify a probe that reached them and returned to 47. The proportion of grants with such a return distinguishes two source populations whose every one-, two- and three-clearing distribution is identical. The difference has the same sign on reserved opening 1503. [Protocol](PLAN.md) · [First opening](readings.json) · [Reserved opening](held-readings.json)

## What the observers counted

Each word of four source placements ran on one continuing bank. Observer 47 admitted its next single unit after the preceding grant cleared. The grant can make several excursions from 47 before leaving the bounded patch. A target answers when one excursion visits the target and returns to 47. Every issue is matched to its recipient by door, ordinal and payload. We count a grant at most once in each category, including grants that never returned in the original 64. In the positive control, the third grant on word 0000 stopped at 13. The missing onward portion reached 47 when 13 resumed its ordinary service.

The table gives the mean count on the eight even four-sign words minus the mean on the eight odd words. All sixteen words have the same total funding. Entries are exact finite differences per 64 grants.

| Reading | Opening 1502 | Reserved opening 1503 |
|---|---:|---:|
| All 47 credit increments | 0 | 0 |
| Grants returning to 47 | −1/8 | +7/4 |
| Grants returning through 13 | −1/4 | +3/4 |
| Grants returning through 51 | +1/4 | +11/8 |
| Grants returning through either target | **+3/4** | **+7/4** |

For the last comparison the even and odd means are 29¼ and 28½ on 1502, 35¼ and 33½ on 1503. Counting every return loses the distinction. Each of the sixteen words gives exactly 137 credit increments at 47 on opening 1502 and 144 on 1503. Retaining the credit increment at each grant recovers all five accumulated source counts on either opening with a calibration for that opening. On 1502 the first minimum parity reader uses grant numbers 17, 47 and 62. On 1503 those same three windows give **(0,1,1) for all sixteen words**; there the first minimum uses grants 3, 20 and 59. All singles and pairs were tested. [Dictionary and transfer](comparison.json)

## Did the source reports create the signal?

On each 1502 history, the comparison apparatus was paid in three ways. First it made its usual earlier comparisons and 15 paid 30 before 51’s final marker. Next it made those earlier comparisons and 15 withheld its final payment. Finally all three earlier comparison stages received the same grants at every home but made no selected early payments; only the ordinary settling service spent their funds. In that arm 15 also withheld the final payment and 51 still marked the window. The full-memory branch on the original experiment agrees word-for-word with the appropriate forced final window. Clearing all pending funds before the probe made **the entire subsequent flight books identical across all three arms**, independently for each source word. On held 1503 all comparison stages used the masked programme. This isolates a four-source effect in 47’s separately funded flights. The measurement applies after clearance. [Matched journals](books.json.gz) · [Held journals](held-books.json.gz)

## Test of the physical area premise

For independent renewals parameterized by mean source sign t, the coefficient of t⁴ in a fixed reading’s mean equals half its even-minus-odd difference. The either-target count has coefficients 3/8 and 7/8 on the two openings. Under the [fixed-proper-volume and count-entropy premises](../../../work_equilibrium/README.md), the four normalized area slopes at t=±½, ±¾ must be −atanh(t). Those slopes require the quartic coefficient −(4/15) ln(49/27). Suppose one gain converts the either-target count to normalized area on both openings and each opening can add its own arbitrary correction of degree at most three. Even allowing either sign of gain, **at least one of the eight required slopes then misses by ln(49/27)/25 ≈ 0.02384 or more**. The proof subtracts the two odd slope residuals at ½ and ¾ to cancel all lower terms, then eliminates the common gain between openings. [Lean certificate](ProbeGain.lean)

The openings, four-source distributions, bounded patch, external funding and 64-grant detector are specified preparations. No elapsed proper time, fixed proper volume or transverse face area has yet been identified by this experiment. The result rules out one common calibration of this instrument under the stated entropy premise. Other reconstructions and richer source-dependent corrections remain open.

## Replay

Use the repository’s NumPy-enabled interpreter for `-IB acquire_probe.py` and `-IB held_probe.py`. Standard-library Python runs `-ISB read_probe.py`, `-ISB read_probe.py --held` and `-ISB compare_probes.py`. Check `ProbeGain.lean` with the repository's Lean toolchain. The compressed journals pool repeated byte strings and record windows losslessly. Each native replay reproduces the full archive.
