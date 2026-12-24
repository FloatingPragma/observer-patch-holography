# Can a local clock timestamp a signal that disturbs it?

**1, 2a and 2b · OPH-09.** The [whole-sphere preparation](PHASE.md) fails on Levels 1 and 2. Try a local preparation with a provable interior. The final law remains open.

## A constructive comparison

On the [regular chart](../hinge/packet_clock/FIELD.md) write $M=I+X+Y$. The two parts of the signed adjacency have blocks $-M,M^T$. A sign pattern $u$ with $v=M^Tu$ also a sign pattern and $Mv=u$ would solve the steady-clock constraint inside the chart. A search on periodic arrays found such an algebraic pattern. Use index 20721 in base twelve. On parity $(x\bmod2,y\bmod2)$ take the digit $j$ at position $2(x\bmod2)+(y\bmod2)$ from the right, starting at zero. Put $a=\lfloor x/2\rfloor,b=\lfloor y/2\rfloor$. With $f$ chosen from $a,b,a+b$ by $\lfloor j/4\rfloor$, use $u=(-1)^{a+b+\lfloor(f+(j\bmod4))/2\rfloor}$. Verify the identities on all 64 residues. Use the resulting signs on the two parts of the chart. This algebraic construction alone is no reading.

Use pilot openings 14130327, 14130328 and 14130329 on Levels 2, 3 and 4, with root zero. Use centres 15, 63 and 192 and chart radii 5, 10 and 16. Align the chart to each pilot’s delivered signs and leave the exterior frame unchanged. Settle the prepared sphere afresh. From each centre’s first two groups predict the undisturbed readings through the chart radius.

## A signal and its appointment

The chart has six rim homes reached on unique shortest paths, two through each lane. Choose the smallest address among them entering through a repeated lane of the first clock triple. Switch only that rim home. Predict unchanged earlier groups by locality and first possible change along the selected lane. Test whether the change actually arrives. The controller knows the path. The reader gets only the undisturbed calibration and a triple without a position label.

* Compare all positions from three through the radius. Drop each lane in turn, allowing a free positive gain on the other two. Preserve all compatible positions and dropped lanes. Test whether the signal and clock can be read simultaneously.
* Check if any two observed lanes could still agree. A continuous change of phase within the calibrated band and a common gain must leave a pair equal. Failure of that test distinguishes a signal from this particular retiming.
* Execute both Hinge Ratio and Hinge Pairs on the complete spheres. Compare the size and direction of the incoming change. A different amplitude does not by itself give a different clock rate. Report ties, limits of resolution and what geometric input was supplied.

Use exact integer Pairs. For Ratio enclose exact packets with a fixed precision execution of every local operation, including the exterior. Prove an error bound, check with an independent update and compare against exact rationals on Level 2. Refuse a decision if the error permits an alternative. Keep the two laws and their receipts separate.

## A different lane and a finite reader

The first three recoveries all used lane two. The change on Ratio at Level 4 was about $2.9\times10^{-12}$. Separate the real-valued inference from any claim about a detector with a finite alphabet.

* Give the reader an unknown gain of $7/5$ on the arriving triple. Compare all integer positions in the declared window again. Round each measured word to the nearest multiple of $2^{-b}$ in detector units. Sweep $b=0,\ldots,56$ and carry half a bin of error. Certify the rounding from the execution enclosure. If a bin is uncertain, keep both possibilities. Require a unique position and omitted lane, and disjoint intervals for all three readings. Report the first precision at which this holds for every tested finer setting. This is a finite sweep at one gain.
* Predict the incoming change using only the ordinary calibration, contact path and announced source switch. Along the unique path, only one incoming lane at each intermediate home can have changed at the earliest arrival. Propagate its change from the ordinary readings. On Ratio include its contribution to the local square. On Pairs keep the weight one. Use the resulting prediction to test the first examples retrospectively.
* Reserve two new complete Level 3 openings with seeds 14130330 and 14130331 and root zero. Use home 63, cyclically rotate the regular chart at the centre by one and two positions respectively and choose the other end of the eligible list (greatest address). Keep the chart radius ten and put the switches at distances seven and nine. Give each reader the window three through ten. Execute to the first arrival and give the reader only its first two groups and the triple with its position withheld. Check a precomputed pulse prediction before and against each switched run. Keep both laws, ties and any loss of precision.

## Remove the lane selection

The first five trials deliberately entered through a repeated lane. A clock report has two equal words. If a pulse changes only the third word, discarding that lane leaves two identical entries and the unknown gain may hide the position. Keep the ambiguity on record.

On a fresh Level 3 opening with seed 14130333, root zero and the unrotated chart at 63 out to ten, switch each of the six homes at distance six reached by a unique shortest path. Use both laws. Require a path prediction per source. Give the local reader only the centre calibration and one triple, searching groups three through nine. Record every compatible position and lane. Try the same reader with the absolute gain supplied. Also test whether the three immediate neighbours can resolve the position by majority from their separate triples with individually unknown positive gains. Supply their event alignment explicitly. The two neighbours off the path should still carry undisturbed readings by locality. Count only unique predictions and report any failure of the local test alongside the joint result.
