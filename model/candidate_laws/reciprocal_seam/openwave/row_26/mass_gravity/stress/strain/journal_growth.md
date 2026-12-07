# What the dimer observers learn from one another

The original Level 2 journals give a direct example of an expanding shared history. Initially owners 82 and 94 each have only their own sharp-load reading. After both have made their first journal update, each can produce both origin reports. After their sixth updates they have **42** matching reports. At closure both hold the same **317**. The two observers seal at their own local versions 25 and 24, respectively. [Original receipts and bounded reconstructions](journal_growth.json) · [Reader and controls](journal_growth.py)

A fact in this comparison is an original owner’s address paired with that owner’s sharp-load reading. Thus two owners that report the same load contribute two distinguishable facts. The table counts the intersection of the two catalogues. To check a match, the observers compare the origin, value and their own first receipt. Some reports came through different suppliers. These counts alone supply neither entropy in physical units nor a measure of spatial volume.

| Local version of each owner’s receipt | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Level 2, matching original endpoint records | 0 | 2 | 6 | 12 | 19 | 29 | 42 |
| Level 202, matching endpoint records reconstructed on both cuts | 0 | 2 | 6 | 14 | 23 | 34 | 47 |

Selecting the same local version number specifies which two receipts to compare later. It makes no simultaneity claim. At different versions the two records can also be compared. For example, keep the right owner’s home receipt while advancing the left to its first update. Exactly **one** fact is now common. Advance the right to its first update too and **two** are common. Re-offering an origin already present adds zero. The two original Level 2 home readings are both 1. At their second updates, the six shared origins are 82, 83, 89, 94, 95 and 313, each reporting load 1. The witness table retains the first local version and supplier at each end.

## What the production deposit contains

The complete Level 2 archive records first arrivals, ingress slots and sharp values for all 320 owners. The reader decodes the two deposited endpoint histories and independently reconstructs their first six updates using reciprocal enrollment, the lowest native ingress slot in a tie and the previous-version rule. Every origin, value, local arrival version and ingress slot agrees. [Release and journal scope](../../../../../RUNS.md)

Both Level 202 cuts deposit the selected **observer 0** journal. Its native address is the published run base plus offset **1597151118**. Its earliest receipt from dimer owner **1597173375** is at its local version **55**, and its earliest receipt from the other owner **1597173372** is at version **56**. Both origins report load 2. Observer 0 received both through slot 0 from offset 1597151106, at supplier versions 54 and 55. The first 39,816 bytes of the original indexed arrivals cover these versions and agree on the two cuts. The receipt records the bounded-prefix digest and its source index. [Selected-observer data interface](../../../../../cloud/reader.md)

The Level 202 local sequence in the table is an exact reconstruction from the released material rows of the two owners and their nearby suppliers. The two cuts agree. Each incoming home value is cross-checked against the first reciprocal sharp reading. The mounted release has no separate production journal deposit for either of these two endpoints. Observer 0’s local versions date its reception of their reports. The two source owners’ proper times remain unspecified.

## What the controlled replay changes

The literal local journal engine replays the two endpoints and their actual first-write inputs in ascending and descending dispatch orders. The first local catalogues are identical to the independently reconstructed ones. The common counts go from 0 to 1 to 2 when comparing version pairs $(0,0)$, $(1,0)$ and $(1,1)$. All physical contact settings stay fixed. Neighbours beyond the retained patch cannot influence either endpoint’s first update. [Literal versioned repair](../../../../../experiments/causal_order/versioned_repair.py)

The production journal’s instrument records sharp loads and how they were shared. Its fields carry no proper radar interval or exchange frequency at the matched journal updates. The stationary vacancy, the Ramsey preparation and the radar tap were commissioned on separately prepared copies. The equal values reported at the two native production origins and the distinct dimer stock orders prepared for spectroscopy describe different measurements. The local evidence establishes growth in mutually comparable facts. To infer a changing proper separation requires the corresponding clocked signal records or a finite theorem connecting the measured information to them on that observer family. [Independent gap measurement](spectroscopy.md) · [Clocked source ranging](ranging.md) · [Controlled shared-signal experiment](shared_range.json)

With the current release mounted, reproduce the comparison from the research checkout:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.stress.strain.journal_growth
~~~
