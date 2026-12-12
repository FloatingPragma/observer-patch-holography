# Can observers agree which way to cycle?

**Yes, using the two ends of one recorded transfer.** The catalogue's grouped energy leaves that choice open. The individual readings orient the three launch positions before a detector port is selected.

[Footprint 79044096602096](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044096602096) contains three strict repairs around face 4096602096. The offsets below use the [recorded address base](landmarks.json). Both owners report in thirds of the chosen unit charge. Each row points around the face, from gateway slot 0 to its peer's slot 2.

| Observers | Material ports | Initial charges | Settled charges | Outward changes |
|---|---|---|---|---|
| 1365534112 and 1365534480 | 8 and 10 | 0, −3 | 0, −3 | 0, 0 |
| 1365534656 and 1365534560 | 2 and 1 | −3, 0 | 0, −3 | +3, −3 |
| 1365534032 and 1365534160 | 0 and 3 | −3, 0 | −3, 0 | 0, 0 |

The endpoint records give the following finite test. Hide every address, port, service rank and third-receiver result. There are twelve ways to match the two readings of the hexagon if only adjacency is known. Keeping the alternating strict seams leaves six. Marking which seam transferred charge leaves two. Retaining which end read +3 picks a direction around the face and leaves **one**. In this convention a step of the [booked cycle](../tours.json) advances by two edges. Reversing the common charge convention would reverse the two complex labels. A common starting site for the cycle does not affect its eigenvalues.

The signed sums around 4096602096 and the adjacent 4096602337 are +3 and 0. The one transferring seam contributes $3^2/18=1/2$ field unit to the catalogue's strict formation energy. Ten footprints, including this one, share all the grouped profile columns. The sharp reading at 1365534112 is neutral. A *separately prepared* terminal comparison from there gives lower Z at 1365534115 with partner 1365534480. Combining them as a single delivery would misidentify the source. The later [echo preparation](../README.md) changes the stocks and adds coherent controls on this wiring.

## What the orientation buys

For the three complete launch words $|j\rangle$ indexed in cycle order, the normalized tag $k$ has amplitudes $\exp(-2\pi i k j/3)/\sqrt 3$. A sharp location record has probability $1/3$ at each holder for every tag. Any subsequent analysis of that record and fixed catalogue data gives the same distribution for all three. The three disjoint transfer links preserve the equal probabilities at the receiving stations. Copying the holder before the comparison also removes the phase distinction if that copy is discarded.

A supplied phase-sensitive control resolves the distinction. Split equally between idle and one forward cycle, then recombine with relative factor 1 or $-i$. The bright probabilities are $(1+\operatorname{Re}\lambda_k)/2$ and $(1+\operatorname{Im}\lambda_k)/2$, with $\lambda_k=\exp(2\pi i k/3)$. Their pairs are $(1,1/2)$, $(1/4,(2+\sqrt 3)/4)$ and $(1/4,(2-\sqrt 3)/4)$. Reversing the cycle interchanges the last two pairs. These are predicted control readings on fresh copies. The sign reference orients the cycle. Selecting a detector channel, assigning work to it and relating that work to rest energy each require additional evidence.

## Reproduce

Release `20261203-electric-seams-v1`, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From the research root use Python 3.11+ and the sibling Collider checkout. The first command checks the profile, the three Collider receipts and the replay. The second also reads the signed formation shard and requires cryptography and SQLite deserialization.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_11/echo/landmarks
python3 -B "$d/landmarks.py" ../large-defect-collider --verify
python3 -B "$d/landmarks.py" ../large-defect-collider --verify \
  --archive '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
~~~
