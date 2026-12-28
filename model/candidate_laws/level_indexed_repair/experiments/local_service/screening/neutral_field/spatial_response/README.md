# Two sources with the same mean scale give different readings

Observer 7 counted payments coming through the door from 2. In two matched source comparisons on a settled Level 0 sphere, the source changed that count by **20** and **36**. Both drives had the same mean spatial scale on the independently measured contact network. The second covered a wider range of scales. Observer 1 counted through a different door from 2 and confirmed both results. Neither observer received a source grant. [Frozen forecasts](PLAN.md) · [Paid records and reader](read.py) · [Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=spatial-response)

## What the observers counted

A signed source pattern specifies two experiments on copies of the same cleared opening. The positive entries give the stations funded in the first experiment. The absolute values of the negative entries give the stations funded in the second. Both arms get equal total funding within a pair. The dose multiplies each specified grant. Each observer knows which door paid it and counts elapsed credits on its own record. The spatial scale uses neighbours identified in an earlier contact survey on the complete 38-station network. [Earlier calibration](../../README.md) · [Source patterns](profiles.json)

At dose 60, opening 6264, ordinary intake order, observer 7 began on credit 93 and observer 1 on credit 102. Each cell below gives payments received **from 2** in the two experiments. Total local credits include receipts from other doors.

| Source pattern | Mean contact scale | Observer 7 | Observer 1 | Change at either door |
| --- | ---: | ---: | ---: | ---: |
| Narrow, scale 3 | 3 | 91, 71 | 91, 71 | +20 |
| Equal mixture of scales 1 and 5, added | 3 | 165, 129 | 166, 130 | +36 |
| Same mixture, one pattern reversed | 3 | 149, 125 | 150, 126 | +24 |
| Held narrow pattern, scale 4 | 4 | 153, 138 | 154, 139 | +15 |

Observer 7 ended the two narrow scale-3 trials at credit 299 in each, and the two added-mixture trials at 484 in each. The door counts resolve a difference at equal local credits *within each comparison*. In the reversed mixture, even the payer 2 received no external grant. For the five narrow source patterns at scales 1 through 5, both observers measured changes of 60, 30, 20, 15 and 12. Each forecast held on both fresh openings and for both intake priorities. The two priorities share their opening. [All local readings](readings.json)

**What the mean scale misses.** Pool one paid-door difference per station, weighted by the signed source at that station, and divide by the dose and squared source norm. The narrow scale-3 source gives a response of 1/3. Both mixtures give 3/5, including the one with the smaller reading at observer 7. The product of mean scale and pooled response is 1 for every narrow pattern and 9/5 for each mixture. In this calibrated network, that last number alone proves the largest contributing scale is at least five times the smallest. This bound was deduced after the trials. Both frozen mixtures attain it exactly. [Width proof and limits](TURNS.md#what-the-pooled-readings-imply-about-width)

**Holding the funding equal.** At dose 60 each arm of the narrow scale-3 profile received 240 grants; each arm of either mixture received 480. On fresh opening 6267 we repeated the comparison at **120 grants per arm**, using dose 30 on the narrow profile and 15 on the two mixtures. Observers 7 and 1 then counted **10, 9 and 6** extra receipts from 2. The raw ordering of the narrow and added-mixture readings reversed. The normalized pooled responses still gave **1/3, 3/5 and 3/5**. The factor of 9/5 and the width bound refer to the pooled response. [Equal-funding records](budget.json.gz) · [Reader and native reacquisition](budget.py)

## Does the next probe see a difference?

After each drive cleared, station 26 received one separately funded grant at a time. The observers pooled the paid directions of those flights until every working station had issued a payment. At dose 60 every pair gave identical future directions, including the pairs with the different door counts above. At dose 1 on the narrow scale-3 profile the *very first* payment on opening 6264 changed from 26→17 to 26→37. On the added mixture the first difference came at the third payment, where 32 paid either 21 or the collector. Including the unperturbed probes, the four banks make **196 paired comparisons and 2,144 probe flights**. These are exact counts from deterministic preparations. [Notebook acquisition](acquire.py) · [Probe test and whole-turn proof](TURNS.md)

**OW-20 and OW-23.** The receiver comparison gives a way to reject one false signal of a changing interaction strength. A fixed contact response and a change of spatial pattern suffice to give the 20 and 36 readings. A physical running-coupling test needs a common identified current, independently calibrated momentum transfer and a probe whose distribution of scales is measured or controlled. No conversion from contact scale to momentum was used here. The separate dispersion result states what a held physical reading would have to satisfy. [Forecast for the same current](../../../../../openwave/running/README.md)

**Reproduce.** Run `python3 -B read.py` for the receipts, forecasts, widths and covering probes. Run `python3 -B acquire.py` in the candidate’s NumPy and C build environment to regenerate the four acquisitions and compare to the archived books.

A fresh opening tested the exact return period of one hidden source. Station 7 counted 497 extra receipts when all later probe directions repeated after 2,160 grants at station 28. Its count and the later probes together recover an unrestricted integer difference at that donor. For unrestricted sources, a single selected receipt count per payer recovers the full grant pattern. [One observed counter](charge_period/PHASE.md) · [All-source comparison](source_counts/README.md)
