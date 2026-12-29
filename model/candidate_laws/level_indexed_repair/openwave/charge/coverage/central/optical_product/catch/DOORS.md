# Does the same detector work with X facing another neighbour?

**Prediction before acquisition.** The [face experiment](../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/CATCH_FIELD.md) includes 28 deliveries with X ready to pay R and four with X facing L. On the former, the common priming grant should pay R and leave the later L and T books identical to those of the original empty control. Thus a fixed zero learned at L should miss 28 of 32 catches. A matched vacancy and one additional D grant during setup should recover three for each delivery and zero on four negative controls. Test both choices of B and all 27 initial working door settings on local copies. The reference may use the opening doors but must supply neither the unknown holding at X nor the identity of the source to the decoder.

## How to compare without identifying the source (2a, 2b)

Keep L and T, their separate closing neighbours and the original [decoder](README.md). Store a vacant-X reference for each combination of the next doors at D, X and B. D and B each hold one. Compare a question copy to a reference with the same three doors. Give **one grant at X and one at D** to both in setup. L and T close setup and record five D answers with B working, seven with B held. Decode each book with the original lookup. Report the question value less the matched reference value. The reference preparation uses the three door indices. The listeners use only the two sets of setup totals and paired answers. This requires access to matched preparations.

Three facts make the subtraction work.

1. The X grant fills the vacancy in the reference. On a copy with the catch it gives one surplus at X.
2. The extra D grant puts every opening into the calibrated cycle. The finite check follows one excess from D for every one of the 27 door triples. With B working the endings span the 21 calibrated positions. With B held they span the eight positions. All further worker grants remain in those sets, including the extra X grant. The order argument in the [integer proof](README.md#why-this-covers-arbitrarily-large-batches) allows D to go first once X is resident.
3. For any starting doors, the final positions and exits give the same integer as before, shifted by a known offset. In door order the offsets are $(0,1,2)$ at D, $(0,-5,-3)$ at X and $(0,1,0)$ at working B. Omit held B. These follow by subtracting the recipient gain from the payer gain at each step, with D, X, B valued at 1, 3, 0 and L and T at 8 and −1. Every other outlet has zero gain. The reader checks every increment. Identical opening offsets and the extra D grant cancel between the copies. This argument predicts a difference of **3** for an occupied X and **0** for a vacancy.

For the original D→X flight with the later door at X toward R, the opening offset at X is −3. The first grant makes X pay R. Its door advances to L. Neither L nor T receives anything from that payment and the workers are now in exactly the same position as on the old vacant control after priming. No number of later questions restricted to those workers and listeners can recover that lost distinction. R’s ticket, X’s earlier book or the matched reference supplies additional information.

## Paid comparisons

The [new inquiries](doors.json.gz) repeat both physical collars, with the original launch and B substitute in both circulation senses. The [acquisition](doors_acquire.py) checks the original path, prefix digest and complete thirteen-station price panel before branching. Use the [reader](doors.py) to compare against the original bilateral landing tickets after scoring the books.

| Preparation | Fixed procedure reports 3 | Matched difference reports 3 |
|---|---:|---:|
| Caught, X faces L | 4/4 | 4/4 |
| Caught, X faces R | 0/28 | 28/28 |
| Dark or diverted to N | outside the fixed enrollment | 0/4 |

Both settings of B give these same results. The 32 deliveries cover the earlier face experiment’s preparations. They include seven face settings with X facing R. The 27 local controls test a different variation. At every door triple one extra grant at X produces the same difference of 3. This is a positive control for the detector and an alternative explanation of the signal.

**Swap just the reference.** With D facing B and B facing U, the vacant readings including the extra D grant are 1 with X facing L and −2 with X facing R. Using the second reference on the first vacancy gives a false 3. Using the first on an occupied R-facing copy gives a false 0. Thus a charge inference based on such comparisons would require independent matching of the reference and a calibrated interaction. This experiment establishes the reading of the funded detector.

Run `python3 -IBS doors.py` for verification or `python3 -IB doors_acquire.py` with the native dependencies to repeat both physical collars.
