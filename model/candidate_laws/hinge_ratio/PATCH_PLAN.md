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
