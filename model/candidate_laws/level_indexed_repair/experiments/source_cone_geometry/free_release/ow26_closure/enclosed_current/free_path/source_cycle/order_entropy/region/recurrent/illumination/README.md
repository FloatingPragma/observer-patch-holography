# What observer 33 sees when a source keeps paying

Observer 7 bought 18 probes. On the blank, observer 33 recorded two of their terminal debits. When observer 0 bought one grant **before** each probe, 33 recorded **zero**. When 0 bought the same grant **after** each probe, 33 recorded **four**. Each count repeated in the following 18-probe window on the same continuing bank. A probe mark is a one-unit purchase by 7. The terminal debit identifies the numbered exit door. The observers can assign it to its purchase by comparing signed records between successive settled grants.

| Repeated purchases | Probe exits at 7, 33, 65 per 18 probes | All exits at 33 in that window |
|---|---|---:|
| 7 alone | 14, 2, 2 | 2 |
| 0 then 7 | 14, 0, 4 | 8 |
| 7 then 0 | 14, 4, 0 | 8 |
| 33 then 7 | 12, 4, 2 | 16 |
| 65 then 7 | 12, 2, 4 | 4 |
| 0, 0, 7, 7 | 14, 2, 2 | 8 |
| 7, 7, 0, 0 | 14, 2, 2 | 8 |

The three station totals combine six distinct numbered outlets. The [registered six-door counts](PLAN.md) and **every directed transfer** matched on the held continuing run at opening 0002, Level 2 seed 2026, reversed priority. The test paid for 468 grants and 28 independent final door readings. It used the previously surveyed single-grant transitions at seed 1477, ordinary priority. The signature 0002 was chosen from training to make the alternatives separable. All four local door readings recurred at each 18-probe boundary. Their signed credit and debit counts continued to advance. [Native books](books.json.gz)

## Which count persists?

A single opening repeats one orbit. For 7 alone, the 54 measured recurrent openings form three 18-step orbits. Each active funding word in the table gives six nine-step orbits. On **all 54** starts, repeating (0,7) shifts the probe distribution away from its blank. The largest absolute change for any set of outlets is 3 probe counts per 18 on 36 starts and 5 per 18 on the other 18. Reversing the funded pair shifts 6 or 10 counts respectively. Replacing donor 0 with 33, or with 65, changes 2, 4, or 6 counts on 18 starts each. Both batched schedules have exactly the blank's six outlet counts on every starting orbit. These are frequencies over complete cycles of signed purchases.

The ensemble comparison gives a different reading. Weight the 54 initial signatures equally. Each grant permutes those signatures, so at **every tagged probe position** under every schedule the six exit frequencies are (7,7,1,1,1,1)/18. This exact cancellation requires the stated enrollment. The local books alone supply no distribution of initial signatures for a randomly chosen observer. An observer who knows the phase and funding sequence can predict the individual exit. The reader lists the next tagged exit at **every phase of every orbit** with `--orbits`. [Independent reader](read.py)

## One spent grant versus a renewed source

Buy a finite block of *q* centre grants before *N* probes. Swap that block to the end on the same opening. The two orderings have identical totals on every directed door, a property checked for each adjacent swap on every recurrent signature. The change in probe counts across any set of exit doors therefore equals the opposite change in the *q* centre-grant exits. Its magnitude is at most *q*, even as *N* grows. On this apparatus the exact worst displacements are **0,1,2,3,2,1** for *q* modulo 6 equal to 0,1,2,3,4,5. The calculation covers all openings and every possible probe cutoff because a sixth centre grant returns the opening, and a complete 18-probe cycle adds the same outlet totals everywhere. A cutoff at any multiple of 18 has zero residual. This bounds cumulative counts; individual later probe routes may still differ.

When the source keeps paying before every probe, the count shift can instead grow in proportion to the number of cycles on one opening. Swapping the **same combined purchases** preserves every untagged outlet total, including the eight at 33. The choice of donor, admission order, starting orbit and probe label all matter to the measured effect. Funded routing predicts these observations on this grounded aperture. An independent calibrated bearing, travel duration and link to a gravitating source remain open for OW-27.

Reproduce the held acquisition with `python3 -IB acquire.py` in the scientific environment. Run `python3 -IBS read.py` to check the forecasts, local funding ordinals, each signed path and the finite count identities.
