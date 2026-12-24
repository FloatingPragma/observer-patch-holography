# Can distant receivers read a gap after losing the source?

[Hinge Pairs](README.md) · [Earlier spatial comparison](BALANCE.md) · [Clock](CLOCK.md)

**1, 2a and 2b · OPH-09 and OPH-11.** Before identifying an excitation we need to distinguish its local frequency from a response that also propagates. Test a prediction of the [signed spatial comparison](../hinge/packet_clock/FIELD.md) on the same releases as a separate single-home clock. The final law remains open.

## Preparation and information cut

On Level 5 use the [six regular disks](CLOCK.md). Set the initial side colour at their centres to 0, 2, 0, 1, 2 and 0 respectively, so the tree touches each interior on colour 2. This choice uses only the tree and contact chart. Use the same preparation as for the clock with residue zero, except for a switch which negates all three opening signs at the first centre in each group of three, preserving the votes. Leave the second as reference. Withhold the third centre's own clock as a separate check. Use the actual repair, with a pilot per law.

* 14130257 loads the first group. Repeat with Hinge Corners, its own pilot and identical controller.
* 14130258 loads the other group and interchanges probe and reference.
* 14130259 loads the first group with neither switch thrown. Require a blank difference everywhere.

Read differences of the two regions in corresponding frames. Use six stations each at 4, 8 and 12 contacts along the straight directions. Each uses only the external reports received there and the returns to its immediate neighbours. No inputs received within two contacts of either centre may enter a pulse estimate. Compile geometric addresses and match local receipt groups separately. Read both the sum and the corner differences. The unloaded differences should be silent.

## Predictions reserved before the releases

In the doubled chart let $T$ add the six triangular neighbours. A compact switch at the origin should give, on the same parity of both coordinates, the even part in $B$ of $T_n(a+b B)$ applied to a unit impulse, up to a constant scale and sign per receiver. Here $T_n$ is the Chebyshev polynomial, $B^2=6I-T$ in the alternating frame and $n$ counts pairs of arrivals. Derive and check the receiver ratios without telling the estimator the load, gain, gap or either coefficient.

1. Estimate $a,b^2$ separately for each channel from cuts 2, 3 and 4 at four contacts. Predict the continuation through 7. Start over at eight contacts using only 4, 5 and 6. Withhold 7. Require agreement in all directions with no training on the third disk. Check the ratio at twelve contacts using the four-contact fit. Compare the sum even where there is no corner signal. Protect the comparison against a wrong station by the standard repetition code, specifying the fault model.
2. Recover the two cosines $a\pm3|b|$. The larger for the differences should equal the smaller **spatial setting's** clock cosine on the third disk. The clock reader uses ten sums at that centre only. Check both rates on its last five sums. Test the competing explanation of a gapped oscillation confined to the apparatus plus a travelling copy of only the ordinary sum.
3. At the maximum of $6-T$, compare the curvature of squared principal phase in the propagating difference signal with the slope of squared phase for the sum in the same chart. Test whether a common speed and clock could give the same leading coefficient for both. Also use the centered difference. Keep the two interpretations separate. Neither coordinate distances, the chart's wave numbers nor the delivery interval have an independent physical calibration.
