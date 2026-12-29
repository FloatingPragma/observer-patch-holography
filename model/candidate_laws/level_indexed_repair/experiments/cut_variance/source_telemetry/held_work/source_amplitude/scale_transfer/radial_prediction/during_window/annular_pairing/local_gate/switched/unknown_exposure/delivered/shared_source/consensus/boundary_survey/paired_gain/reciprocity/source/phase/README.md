# Can the other observers count how much each silent source supplied?

On four 96-launch runs observer 95 received 11 payments. Its own book and the total put the contribution from home 43 between 39 and 58. With one additional reading from each other interior observer, the split is **exactly 48 from 4 and 48 from 43** on every run. The contact graph and ordinary cyclic service determine the meter. Both candidate sources withhold their journals, door readings and funding from the reader.

| Available to the reader | What it determines |
|---|---|
| All forty passive rim receipt counts, added | The total admitted dose on a completely discharged run |
| Six signed rim counts plus the other interior homes’ door remainders | The dose admitted at 43, if 4 and 43 are the only possible sources |
| The difference of those readings | The dose admitted at 4 under the same assumption |

**A door remainder is a local measurement.** Each interior observer discards every complete cycle through its three doors. For one or two issues left over it reports the first door and the remainder length. A home with a zero remainder reports zero. The journals record the actual door order. This comparison pools the completed books offline and requires no clock synchronization. The estimator reads the rim counts and the remainders. The independent funding records enter when scoring its answer.

**Why it is exact.** Give six selected rim observers signed weights and all other rim observers zero. Each interior home has the mean weight of its three neighbours. Choose the rim weights so every neighbour of 4 has weight zero and every neighbour of 43 has weight one. The six constraints have a rational solution on this graph. The weights at 4 and 43 are consequently zero and one. Every issue from either source changes the weight by zero. Along each completed trip the changes in weight sum to its exit weight minus its starting weight. At each home a full three-door cycle cancels. The sum of the weighted exit counts minus the changes on the remaining door issues therefore gives exactly the amount launched at 43. Subtract it from the total received to recover the amount at 4.

The identity permits arbitrary nonnegative integer doses, starting door positions and legal orders within the finite apparatus and register limits. It needs a known contact map, ordinary cyclic service, the two-site support, matched survey endpoints and complete discharge. The largest absolute rim weight in this solution is about 77.1, so errors in counts can matter.

**Where it works and where it fails.** All 18 on-support runs recover the funding exactly, including an empty run, one unit at either source, asymmetric mixtures and different orders. The four larger runs reproduce every rim observer’s entire terminal word stream from the [separate assay](../README.md). An off-support unit at home 0 returns a fractional estimate for 43 and flags the violation. Three units at 4 and one unit at each of its three neighbours instead give identical rim counts and identical compressed interior reports on both placements. The latter appears to supply three units at 4. An unrestricted profile needs another measurement. Rim counts on their own also have an exact limitation at low doses: choose the ready doors along 4 → 13 → 24 → 43 → 66 → 95. A unit from 4 and one from 43 on separate copies each give a single receipt at 95. This is a construction on the allowed orientations of the same cut.

These are admitted units of work. A mass interpretation needs an independent energy or inertia calibration. An excess-gravity prediction also needs independently ranged motion and light. [Exact meter](read.py) · [Results](readings.json) · [Preparation](PLAN.md)

Run `python3 -ISB read.py` for the rational reader and `python3 -IB acquire.py` to remount the 22 runs. [Observer records and independent funding](books.json.gz)

[Counting crossings of nested boundaries](shell_flux/README.md) recovers the admitted work in all nine contact shells on these same 22 clearings, including the two cases that tie at the outer rim.
