# Native triangle order changes a local meter through the ordinary gateway

An adjacent receiver on the archived level-202 optical circuit can distinguish the order of the same three native triangle turns from its own material and reserve readings. Across 16 held dates, the two simulation stations classify the balanced source choices correctly on **50.2268%** and **50.2239%** of launches. The opposite receiver's complete meter law is identical for both orders. At both receivers the corrected incoming work is **exactly zero**. Replaying the ordinary posted comparison restores the entire adjacent contrast using only local payment. [Design](DESIGN.md) · [Recorded counts](records.json)

## What each observer records

The source uses row 7,961,447 port 10 on the original return circuit. Two orders traverse the seams on ports 0, 7 and 10 at the same three-minus calibration for three laps. At the next ordinary gate a fresh eight-shot comparison chooses one of nine posted counts. Its endpoint action is the usual product of two local turns. A parked receiver and an unturned source are separate controls. The two stations sample 4,194,304 launches per key, reserve setting and date. The dated simulation preparations reproduce **29,760** archived comparison bits and **2,880** terminal bits. The commissioned triangle turns and local meters are new controlled replays starting from those preparations. [Certified return and custody](../../row_11/large_slice/boson_search/closed_return/README.md)

Each local receiver records an entry rung, an exit rung and its remaining reserve. Independent local Ramsey measurements give marked and clear reference gaps of **0.27902** and **0.73019** radians per reference turn, each with simultaneous 99% half-width 0.00396. On day 905 a forward source gives an adjacent raw gain frequency of **1.431–1.436%** across the two stations. A reverse source gives **1.955–1.956%**. The corresponding prerecorded-count replays give **1.419–1.428%** and **1.945–1.962%**. The exact conditional law at that date gives total variation 0.010382 on the complete adjacent meter readings. A decoder using that law reads only the local meter and the date. Its accuracy is a repeated-trial distinction with a small advantage over chance.

| Pickup | Reciprocal keyed half-return offers | Material half-return mean, outward and reciprocal | Corrected work |
| --- | ---: | ---: | ---: |
| Adjacent row 7,961,450 port 8 | 1 in both directions | 2.00031 / 2.00568 | 0 |
| Opposite row 7,961,437 port 0 | 7 in both directions | 13.98643 / 13.99634 | 0 |

The range instruments use fresh independent draws at the same ports. The first measures the return of an authenticated key along booked contacts. The second measures a retained marker's wait for successful contacts. Their records supply two operational ranges in offer units. [Key and marker protocols](../relay_cut/README.md)

## Finite consequences of the measured support

At every count a local meter word satisfies `exit + remaining reserve = entry + initial reserve`. The signed material increase minus the reserve debit is therefore zero on every outcome, including idle, blank and parked records. With an empty initial reserve the raw positive-gain event also has empty support. The separately prepared one-rung transfer control retains the comparison output and gives positive corrected work with probability 1/2 at every count. Its recorded positive frequency spans 49.9754–50.0382%, and the ground comparator gives zero. The witness establishes exact ordinary work balance for the staged local instrument. [Finite work and conditioning identities](OrdinaryPickup.lean) · [Retained material transfer calibration](../../row_11/large_slice/boson_search/native_absorption/README.md)

For any local meter event its ordinary probability is the sum of the nine local conditional probabilities weighted by the fresh posted-count law. Independently reading each of the stored count classes recovers the same mixture. The opposite receiver is outside the source's active material component. Every crossing between active components gives the identity for all nine counts. With the same local preparations and appointment draws, the opposite component's material and work records therefore agree at every later appointment of that schedule. Its incident gateway's posted comparisons can still record information about the neighbor. The finite result concerns the local material and work meter. [Finite receiver implication](OrdinaryPickup.lean)

For this preparation the ordinary native channel supplies an adjacent key through the comparison-conditioned local turn. The full electric row still needs a charged preparation that gives receiver-local corrected work beyond that channel and an independently calibrated physical range. The supplied spanning-face experiment gives a separate local key on its declared coupling. [Spanning-face comparison](../local_work_pickup/README.md)

From the reverse-engineering-reality root, verify the recorded simulation and the finite implications.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.ordinary_loop_pickup
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/ordinary_loop_pickup/OrdinaryPickup.lean)
```
