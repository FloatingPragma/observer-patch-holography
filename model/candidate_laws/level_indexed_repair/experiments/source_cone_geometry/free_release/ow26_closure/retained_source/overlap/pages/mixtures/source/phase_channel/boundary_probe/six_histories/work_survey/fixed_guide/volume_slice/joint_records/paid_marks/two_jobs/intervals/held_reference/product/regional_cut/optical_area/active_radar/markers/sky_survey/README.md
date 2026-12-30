# The ruler at the instant the third reply arrives

At M’s gate-40 launch, the two outer stations L and R appear roughly **75° apart or on the same port**, depending on the writer records. These angles use a locally purchased work ruler. The direction change between different physical doors and the clock reading of each return can also be read directly from M’s notebook. [Three-reply experiment](../README.md)

| Writer word | M ticks to L / R | L–R work angle, 96 grants per buyer | Work angle at 48 grants |
|---|---:|---:|---:|
| 00 | 4 / 5 | 75.48° | 74.66° |
| 01 | 6 / 5 | 75.05° | 74.66° |
| 10 | 5 / 6 | 74.70° | 74.89° |
| 11 | 6 / 6 | 0° | 0° |

As soon as the third distinguishable answer arrives, copy the service that delivered it. The record includes any remaining receipts in that service. On separate copies run the unaltered remaining traffic, then compare its issue counts with six independent funded clearances from the same cut, one for each buyer. The buyers are Z, L, M, R and the two other neighbours from which M receives its signals. Combining each pair’s two self-responses and two cross-responses gives its squared work distance. Their Gram matrix gives the tetrahedron’s volume and the angles between M’s three incoming directions.

**All fifteen purchased distances agree across all 24 cuts at each dose**, including the other launch marks and the both-late controls. At 96 grants the original Z,L,M,R work volume is 0.085489. At 48 it is 0.085273. When the three reports occupy distinct ports their three incoming neighbours span a work triangle with squared area 237983/1327104 at 96 grants or 19321/110592 at 48. When two directions share a port the corresponding projected triangle has zero area at this resolution. The tetrahedron measured by all four observers still has positive volume.

At mark 40 only 00 spans all three incoming directions. At mark 43 only 10 does. At mark 2 none does. Under the fair-marginal mixtures of the entropy experiment, write t for the fraction of agreeing writer pairs and F for the full triangle area at one fixed dose. The mean apparent areas at marks 40 and 43 are respectively Ft/2 and F(1−t)/2. Their slopes have opposite signs even though the surveyed volume and source ensemble agree. A single positive area normalization therefore cannot make both snapshot means cancel the same entropy derivative. This identifies a timed optical response to the source and limits its interpretation as a stationary proper boundary in the gravity theorem.

[Survey plan](PLAN.md) · [96-grant records](range-96.json.gz) · [48-grant records](range-48.json.gz). Run `python3 -IBS read.py` to check the cuts, matched purchases and angles. Reproduce the acquisitions with `python3 -IB acquire.py` and `python3 -IB acquire.py --held`.

The [comparison with the surveyed station directions](bearing/README.md) gives the point-bearing error M would infer on this same ruler. It allows M to rotate its instrument independently on every launch.
