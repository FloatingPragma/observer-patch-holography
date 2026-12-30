# Can Ada and Bea read a third of a turn on their existing phase detector?

**Yes on a directly loaded wave.** The same work channel read −255.999705 for zero relative phase and +128.000015 for either third turn. A second channel, held out of that comparison, read 0 or ±221.701524 and distinguished the two signs. At the Level 5 catch, four donor preparations still deliver the same first new word to observer 1574. A connection that transfers their product phase into this chamber remains to be measured. [Source-phase prediction](../README.md) · [Detector registration](PLAN.md)

### The blind test (2a, 2b)

At the link between bins 31 and 32, use the earlier ±1 and ±i standards and the commissioned real hopping of −128. For an equal-magnitude load with upper-to-lower phase $\theta$, the two work differences predict $-256\cos\theta$ and $256\sin\theta$. Both inherit the previously established absolute error below 0.003974 in chamber units. No gain was fitted on the third-turn settings. Only the eight direct loads changed. The six masks, two numerical dwells, word encoding and native Level 202 carrier were those of the original instrument. [Reference measurements and precision proof](../../../../photon/phase_pairs/chamber/loading/step/README.md)

| Load revealed after scoring | Masked slots | Real work | Perpendicular work | Held prediction |
|---|---|---:|---:|---:|
| Equal bins, zero phase | 1, 8 | −255.999705 | 0 | 0 |
| Equal bins, −⅓ turn | 2, 3 | +128.000015 | −221.701524 | $-128\sqrt3$ |
| Equal bins, +⅓ turn | 5, 6 | +128.000015 | +221.701524 | $+128\sqrt3$ |
| Prepared entirely on either side | 4, 7 | 0 | 0 | 0 |

Slot numbers were shuffled before acquisition. With the preparation key withheld, the reader decoded both observers’ books and used the real channel alone to label a slot zero-angle, third-angle or off-link. That fixed the perpendicular magnitude. Its sign could then distinguish the two orientations relative to the earlier +i reference. Opening the key confirmed all eight predictions. Changing only the common phase reproduced all twelve words for every on-link setting. The two off-link controls independently check which pair of bins the mask selects. Each exposure used 230,854 paid transfers. Ada at home 0 had the twelve words by credit 25,405, Bea at home 5 by credit 51,546. The modelled work is a chamber unit; the native receipt clocks date its delivery. [Masked detector books](books.json.gz) · [Loader key](preparations.json) · [Independent scorer](read.py)

### What reached observer 1574?

On the complete Level 5 sphere grants at 0, 10, 4 and 2 gave 1574 the same incoming payment from observer 1571 on issue 2322, arriving on 1574’s credit 2320. Its first new compact entry was `fc` in all four cases, from the same opening hand and local counts. This includes both +1 donors, the −1 donor and the zero donor in the coarse source orientation. An appointment or load determined solely from this common local input would give the chamber the same setting every time. The commissioned chamber’s acquisition accepts a supplied bin wave. It has no input from these Level 5 products. The two experiments therefore establish a detector capable of resolving the proposed contrast and an unresolved transfer between product and detector. The optical data supply no electric-charge reading on the caught product. [Local source and current control](../../caught_response/README.md) · [What a separately installed directional report can transfer](../../../../energy/flight/direction/README.md)

### Would an unknown phase reference hide the difference?

Suppose a retained product transfers the **full**, coarse source phase into this balanced analyzer at a common visibility V, where V=1 is the calibrated balanced load. The three enrolled preparations from 0, 4 and 2 would have angles separated by one third of a turn. Even with an unknown common phase offset and an unknown common additive baseline, at least two predicted readings on the real channel would differ by **384 V** chamber units or more before rounding. The [caught trials](../../caught_response/README.md) give identical seven-station words **and bids** across these donors for each fixed choice of source direction and retention. Any analyzer using only those records and common independent settings has the same expected reading for all three. At full visibility, at least one such forecast therefore misses the proposed phase signal by at least **192 units** before allowing the meter error of 0.003974.

To see the bound, project three equally spaced unit-circle points on any line. By rotation and reflection symmetry, the reference angle δ lies between 0 and π/6. The greatest and least projections are cos δ and cos(δ+2π/3). Their difference is √3 cos(δ−π/6), at least 3/2. Multiply by the detector amplitude 256 V. Calibration of V on the actual product remains essential. This bound concerns the full exposure. The finer-exposure prediction at donor 2 is a separate test. Both require an input that can carry a phase distinction from the release.

Run `python3 -IBS read.py --blind` to score the archived words without opening the key. `python3 -IBS read.py` opens the key after scoring and checks the four Level 5 tickets. `python3 -IB acquire.py` reproduces the eight exposures in the native NumPy/SciPy environment.
