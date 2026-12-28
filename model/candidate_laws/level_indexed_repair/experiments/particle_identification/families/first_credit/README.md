# Can the first capture identify a persistent source label?

**2a · Observer 1841 identifies the first funding donor in all 48 serial releases from its first receipt alone. On 24 joint releases its best possible first-receipt identification is 16/24, even with all four report bits and the guide setting.** On those joint releases, every donor-defined label recoverable without error at the first credit has the same value on all six donors. A second receipt, or a separately compared report from fork 1960, resolves the ambiguity. [Passive capture and work calibration](../../energy/guide_balance/reactions/in_flight/donor_readout/README.md)

The observable is the actual payer and mark at 1841’s first credit, before any debit. For the independent reference answer, match each issue to its receipt by payer, payee, directed ordinal and payload. Leave one resident at each relay and try every allocation of the available excess grants. Each recorded pair has exactly one ordered assignment of donors to 1841’s receipts. The four-bit donor marks are supplied. The first-credit scoring uses them as readings; the funding assignment uses the availability of the grants. [Native books](../../energy/guide_balance/reactions/in_flight/donor_readout/books.json.gz) · [Independent scorer](check.py)

## Five collisions connect six donors

Each row gives two distinct donors that produced the **same entire first book** at 1841 on the indicated guide. Any answer about the first donor obtained from that book must agree on its two entries.

| Guide | Payer at credit 1 | Mark | Compatible first donors |
| --- | ---: | ---: | --- |
| Short | 1888 | 7 | 2027, 1875 |
| Short | 1888 | 11 | 2027, 1977 |
| Short | 1888 | 13 | 2011, 1977 |
| Long | 1846 | 7 | 1835, 1875 |
| Long | 1846 | 11 | 1913, 1977 |

Only four donors fund first arrivals on either joint guide. On the short guide all four are connected by the first three rows. On the long guide all four are connected when the mark-13 collision between 1835 and 1977 is included. The two sets overlap at 1875 and 1977. Thus a source label that survives changing the guide has only one distinguishable class on this instrument. The maximum number of correct donor guesses is eight of twelve on either guide under equal enrollment. Removing the marks, or marking the two donors at each inlet alike, lowers the combined maximum to 8/24 for joint and 24/48 for serial releases.

## The extra bit has a physical witness

On joint releases, disclose whether inlet 4 fired. With 1841’s first receipt this one bit identifies the first donor in **24/24**, even when the guide setting is withheld. The six solo releases calibrate the marks. The earlier unmarked runs calibrate which payers can arrive first for each inlet pair and how joint releases exchange exits. Disclosing just the second payer at 1841 supplies the same decision after the next credit.

Fork **1960** has a positive reading of the bit on its own first credit. Payer **1967** means inlet 4 fired (16/16 joint releases), and **1873** means it did not (8/8). The two first reports together identify the donor on all 72 releases. For serial releases 1841’s solo mark suffices. The fork event belongs to the causal past of 1841’s first receipt on 20/24 joint releases. In the four short-guide releases using inlets 0 and 2, the two reports must be compared separately. Across the 24 joint first-capture histories, the only observer represented in every first receipt’s ticket ancestry, including the receipt itself, is 1841.

The comparison distinguishes early local identification from later reconstruction of a funded route. It constrains assigning a donor sign or family to this first book. Physical electric charge, chirality and rest energy require an independent response of the tracked excitation. Active funding probes change the donor assignments. [Intervention control](../../energy/guide_balance/reactions/in_flight/donor_readout/README.md#where-attribution-fails)

Run `python3 -IBS check.py` from this directory with Python 3.11 or later. It uses only the standard library and the two public archives.
