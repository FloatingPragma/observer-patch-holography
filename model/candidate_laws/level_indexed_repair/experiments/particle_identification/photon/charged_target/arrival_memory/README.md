# A witness reads which arrival first changed the target

The same optical pulse and pilot arrived at target **32676884** in opposite orders. In both cases witness **32676887** received precisely the same ticket from the target on its first credit. It could distinguish the preparations by reading the **original page delivered with that payment**. In one trial the target had recorded its first meeting with the optical mark; in the other it had recorded its first meeting with the pilot's mark. A local substitute reproduced both outcomes. [Ordinary reference service](../../../../../service.c#L32) · [Plan](PLAN.md) · [Bilateral tickets and witnessed pages](receipts.json.gz)

### Preparation and independent witness (2a, 2b)

The earlier optical release from 1940 travels through station 2038 to final payer A = 32676979, which pays the target T. A second payer B = 32676891 sends a pilot directly to T. Use the same target door toward W = 32676887. For this study T and W start vacant. Every ready station can use ordinary service. The first arrival fills T. The second permits one payment to W. No external grant is made at either T or W in the optical trials. Marks are supplied at 2038 (1), T (2), B (4) and W (8). Marks are carried by ordinary union. The first union with exactly two distinct marks writes a page at its author's current receipt credit. Later payments can deliver the original to another observer. [Earlier one-mark target experiment](../MARK.md)

| Preparation | T's ordered arrivals | Page at W on its first receipt from T | T's credit on that page |
|---|---|---|---:|
| 1940 first | A, B | {1, 2}, written by T | 1 |
| Pilot first | B, A | {2, 4}, written by T | 1 |
| Both doors ready, original intake priority | B, A | {2, 4}, written by T | 1 |
| Both doors ready, reversed target priority | A, B | {1, 2}, written by T | 1 |
| Target starts with all three marks, two direct grants | No arrivals | No page | — |

On the first two exposures the target's outgoing word is `39` and W's receipt is `3d` (hex). The issue and receipt encode payload 7. In every trial a separately funded station 32676882 closes the window with one unmarked payment to W. Its ready door is set toward W before the trial. The page remains readable on W's second credit in the four live trials. The direct-grant control reproduces W's entire pair of compact words and both credits but leaves both target pages absent. Receipt alone cannot identify the page.

For the two coincident-service trials, admit the pilot when A first receives the optical surplus, before A pays T. A and B then pay in the same service round. Reversing only T's intake priority reverses which page W later receives. This is a statement about which contact T records first. No observer reads a shared time of simultaneous arrival.

### Which change did the pulse cause?

* With the shutter closed or 1940 dark, B still causes T to write {2,4} on credit 1. T receives only one unit and cannot forward the page. W records only its independent closing payment.
* Remove 2038's mark while retaining the flight. Only B can create the {2,4} page. W reads it dated **2** if the optical pulse arrived first and **1** if the pilot arrived first.
* With 1940 silent, releasing at marked 2038 reproduces both live pages. Giving the same unit to an independently marked A does too. W's readings identify a target-local order distinction; they do not uniquely identify its distant cause.

The 14 preparations reproduce on physical Level 202 collars two and three. They establish an observer-witnessed, persistent change of target memory at fixed incident work and final ticket. The memory setting and route marks are part of the apparatus. A measured change of *carrier frequency*, a target transition between independently measured energy levels, and a held relation between them remain open. The [earlier receiver](../../resonance/README.md) distinguishes drive spacings with a mounted oscillator. The [earlier page transfer](../../gateways/continuation/page/README.md) resolves the writer's credit on another guide.

Run `python3 -IBS read.py` to verify the address-matched tickets, grants and origins, including both physical payers and all closing contacts. Run `python -IB acquire.py` in the simulator environment to reacquire the fourteen preparations at both widths. [Reader and replay frame](read.py) · [Acquisition](acquire.py)
