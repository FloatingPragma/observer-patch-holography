# Why information can outrun a change of work

On the ordinary opening a full visit can pay each of three doors once. This yields an exact comparison for any region of working registers supplied with four units apiece. A source mark can travel one contact per service there. Changing only a single source’s initial stock, by any amount, changes no payments issued by any other station in the uniform region for as long as the following solution applies. The work available to an immediate neighbour can change even while it continues to pay through every door.

**Uniform solution.** First consider a reciprocal three-contact region continued with the same stock and no collectors. Every even-lane site pays three on its first visit. Every odd-lane site then holds seven, pays three, and retains four. After the even lane receives the replies, all sites again hold four. Every hand has made a full turn. Induction gives one payment through every door at every issuing visit, whatever the starting hands. A previously unknown source bit can therefore advance along every shortest path from an even-lane source, using ordinary payments already present in the unmarked control. This calculation concerns the payments and local receipts. The mark is supplied in the opening.

**Change the source alone.** Give that even-lane source any nonnegative integer stock n. Its three neighbours still send it three receipts per round if they continue to pay all their doors. On these receipts the source issues the following totals.

| Initial n | First visit | Second visit | Every subsequent visit |
|---|---:|---:|---:|
| 0 | 0 | 2 | 3 |
| 1 | 0 | 3 | 3 |
| 2 | 1 | 3 | 3 |
| 3 | 2 | 3 | 3 |
| 4 or more | 3 | 3 | 3 |

Indeed, the source pays min(3, max(0, n−1)) and receives three before its next visit. Any one neighbour misses at most two of the original source payments over the entire sequence, for every initial source door. Its stock before issuing therefore stays at least 7−2 = 5. It pays all three doors on every visit. All other sites receive their usual three payments. This closes the induction, including the assumption about receipts back at the source. [Formal source recurrence and neighbour bound](Uniform.lean) For a change from four to any greater stock even the neighbouring payment counts agree everywhere in this uniform solution.

**Where the bounded Level 202 run checks the solution.** Let H consist of the working stations with fewer than three working neighbours. A working station u at distance D from H has the uniform comparison through at least service D. The first omitted contact can alter a local record at H on service 1, and any influence travels at most one more contact each service. Distances here count contacts on the working graph. In the earlier forty-contact survey around 158, **1,807** stations have a positive such prefix. At all **15,125** of their predicted service cuts, the original notebook contains exactly the three expected receiving slots or three issuing doors. In the separate 95-contact experiment the source and its first neighbour U have D = 6 and 7. All six source-funding and door controls on their archived books match the appropriate predictions above. [Ordinary source survey](../README.md) · [Funding and work records](README.md) · [Independent decoder](bulk.py)

The full bounded run contains collectors and eventually clears. This local solution gives a reason for an early light-like information front to be reproducible with ambient funding. Whether a distant observer can later detect a change in the source’s work requires comparing books after the uniform prefix ends. [Observer 5066 does so on its own receipt 658](reach/README.md). A comparison of mechanical payments alone does not fix the energy of an individual radiation quantum. Run `python3 -IBS bulk.py` to repeat the checks.
