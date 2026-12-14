# Which Level 4 junctions already have the six required loads and charges?

**Two quiet contacts match. Neither has the central visit in the middle
at both ends.** On each of the 19 strict contacts with that order the
two central holders report a lower and a neutral upper. The proposed
[transfer](transfer.py) instead starts them with a lower and a positive
single. These are different preparations.

## The comparison

Use the [complete Level 4 records](../../../reciprocal_seam/runs/README.md)
of release `20261203-electric-seams-v1`, seed 2026120113, matched sharp
shot zero. Manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [receipt](quiet_stars.json) pins the archive and reconstructed
electric columns. This is the primary settlement shared with v4.
No free release was recorded here.

Both central holders must have three enrolled contacts. Call them a,b
with a initially vacant on strict contacts and a the smaller address on
quiet ones. Each lists its two other neighbours by increasing Book depth.
The six holders compare their settled load and charge in order
a,b,L1,L2,R1,R2. In thirds of e, L means (1,−3), C means (1,+1)
and V means (0,0). Accept LCCCVV or its reflection CLVVCC.
All eligible sets have six distinct holders and exactly five internal links.

| Central receipt | All | Six holders | Middle at both ends | Correct inventory anywhere | Correct layout by charge alone | Correct layout by both readings |
|---|---:|---:|---:|---:|---:|---:|
| Strict | 218 | 136 | 19 | 0 | 0 | 0 |
| Quiet | 6,571 | 4,070 | 454 | 58 | 14 | 2 |

The last four columns each select from the six-holder column.
Among the middle cases, four have the right inventory in other places
and none match even by charge. Among the 14 charge matches, six have
a double where L is needed and eleven have at least one neutral upper
where V is needed. Those errors overlap. A third **initial** match
at 693–701 fails at settlement because 695 opened with 692 outside
the six and acquired a lower.

| Settled layout | Addresses in comparison order | Depths on ab, aL1, aL2, bR1, bR2 | Supplied outward field in that edge order |
|---|---|---|---|
| LCCCVV | 4182, 4188, 4313, 4183, 4177, 4191 | 44, 21, 36, 35, 45 | −1, −1, −1, 0, 0 |
| CLVVCC | 4653, 4655, 4650, 4645, 4654, 4652 | 26, 24, 25, 17, 43 | 1, 0, 0, −1, −1 |

Depth fixes the visit order locally. It does not measure elapsed time.
Neither set underwent any strict write. The +1 readings do not identify
three distinct colours, their phases or an alternating singlet.

## What a fresh release must supply

On an isolated copy with zero exterior flux the balance condition fixes
each edge uniquely. An arm pointing to a leaf carries minus that leaf's
charge. The edge a→b carries the sum on a,L1,L2. The recorded electric
entries are **changes** and do not fix these absolute fields. The full
settled charge sums to −2,338 thirds. A globally balanced antisymmetric
field on a closed sphere would sum to zero, so this particular sharp
archive cannot itself be that balanced preparation on every holder.

[Replay](quiet_stars.py) and [independent directed scan](test_quiet_stars.py)
from the repository root, with `--mounted` on the first command for the
additional external manifest check.

```sh
python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.quiet_stars
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_quiet_stars.py
```
