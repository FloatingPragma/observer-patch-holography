# How much time does acknowledging a clock signal take?

The earlier calibration assigned 2½ ordinary pilot periods to a gap in which 1950 receives one pilot payment and sends three payments in reply. **The third acknowledgement rules out carrying that calibration to a busier instrument.** Two independent enclosures then contradict every common positive weight for issues. A calibration that dates just the pilot marks survives all ten acknowledgements, with every extra payment retained and strictly dated.

### What changed in the lab?

1950 acknowledges its 437th pilot payment, then its 457th and every twentieth payment through its 617th. Each acknowledgement pays 1949, 1945 and 1947. We acquired one, two, three and ten such turns, and repeated the ten-turn experiment with a wider collar and the opposite service enumeration. The books agree with their plain control after removing exactly the extra issues and their matched receipts for that comparison. The remote station 62737 and the adjoining source, reporting and guide apparatus have the same ordinary entries. For example, 62737 completes 150 circuits and receives 450 payments in the same test window in each exposure. Thus extra local work can change the dating formula even when the distant source records absolutely no change. [Registered comparison](PLAN.md) · [Native replay](acquire.py) · [Changed records](marks.json.gz)

### Two clocks can challenge a third

In the original circuit each of the three observers measures its local service. Per two ordinary pilot periods, 1950 receives two payments, 1945 receives one and sends six, and 1932 receives three and sends three. The proposed common work clock weights each intervening receipt by 1 and each issue by w, using the original rates. Every time interval below begins and ends on a receipt.

| What bounds what after three acknowledgements? | Inner interval (receipts, issues) | Enclosing interval (receipts, issues) |
|---|---:|---:|
| 1950's receipts 400 to 477 lie between 1945's receipt before the first launch and its receipt of the third acknowledgement | 1950 (77, 6) | 1945 (42, 234) |
| 1945's interval from a report receipt to the third acknowledgement lies between 1932 hearing a payment before reporting and hearing the pilot pay again | 1945 (41, 228) | 1932 (115, 117) |

The signed payments establish both strict enclosures regardless of where any issue falls between receipts. The first requires (77 + 6w)(1 + 6w) < 2(42 + 234w), hence **w² < 7/36**. The second requires (41 + 228w)(3 + 3w) < (115 + 117w)(1 + 6w), hence **w² > 4/9**. Choosing different station origins or allowing individual trips and waits to vary cannot satisfy both inequalities. At the original w = ½, just one or two acknowledgements pass every comparison with their frozen origins. Three place an 80-period interval inside 79½ periods. Ten place 230½ inside 223. This excludes one family of clock calibrations. It leaves the question of an individual isolated gap's proper duration open. [Signed enclosure reader](read.py)

### Keep the instrument payments in the books

All 342,000 ordinary signed entries keep **their exact original assigned dates**, including the ordinary entries at 1945 and at the distant source. The ordinary half-weight rates, origins and issue positions stay fixed. When calculating dates from this specific instrument, give its three registered reply payments and three corresponding receipts zero *clock advance*. Place the extra issues strictly after 1950's triggering receipt and in their recorded order. Place each new receipt strictly after its payer and its own preceding entry. The replay checks every subsequent entry at each station and every matched transfer, including the full turn at 1950. All ten acknowledgements on the held book give 171,030 strictly positive transfers. The 300 pilot receipts still admit 299 consecutive unit intervals across this window. All 60 extra signed entries are real and have their own distinct local positions.

This construction demonstrates that the observed work can occur without advancing 1950's calibrated pilot more quickly. It gives an operational clock for this powered preparation. The subperiod positions exhibit feasibility. A different mechanism that also fits every receipt could assign them other durations. Transfer to a released particle, gravitational clock comparison or an SI second needs an independent reading on that preparation. Run `python3 -IBS read.py` for both implications and `python -IB acquire.py` in the simulation environment for the native exposures.
