# Can an empty arm set the zero of the charged band?

**The same stationary negative charge costs $1/4$, zero or $-1/4$ to transfer into the empty arm.** The three answers follow the electric readings on the storage route. Subtracting that route gives the same local work $1/2$ in every case. The [moving-line prediction](BAND_EDGE.md) gives $1/24$ above the centre of the paired bands. Those two references are physically distinguishable in the experiment.

## Charge, region and supply

Use the [zero-field preparation](NATIVE_ARM.md) on replicas of `20261203-electric-seams-v1`, Level 4, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [three strict inputs](arm_copies.py) are 10–11, 154–177 and 663–661. The journal records a double and a vacancy followed by a lower and an upper at each. The replay verifies both collar outcomes and both sharp orders of the fresh writes. Reversing the other order by a dressed swap, or waiting on the selected order, keeps every sharp outcome. The remaining stocks and control bookings are supplied.

The region under test consists of the nine active sites starting at each first owner. The [meter](empty_arm.py) keeps their branch contacts for field readings and parks the branch material. During the dwell all eight internal material exchanges are on at unit gain. The nine positions are prepared either with all upper singles except the negative lower or, on the first arm, all vacancies except the lower. Use the same c4 electric calibration and no extra nearest-neighbour load cost. The [load control](NATIVE_ARM.md) distinguishes these preparations.

For the first source, keep the storage route $10,13,5,7$. In the upper experiment initialize the three storage sites with uppers. In the vacancy experiment the loader has left uppers at 13 and 5. Continue the route through 4 to 1032, initially vacant, and transpose 13 with 4, then 5 with 1032 along the intervening links. These exchanges move zero charge. The three storage sites are now vacant. Close all other contacts of this extended tree. For the other two sources use routes $154,155,153,158$ and $663,662,668,671$, with upper singles supplied.

Transfer the lower from position zero to a storage site at distance $\ell=1,2,3$ by an endpoint transposition. A blank has all nine sites upper or all nine vacant. All branch stocks stay fixed. Only the first $\ell$ storage links change, each from zero to magnitude three. Reverse and check all readings. This is a work comparison of complete preparations with the same inventory.

## Stationary comparison

The measured sum of squares is 131 with the negative lower at the first mobile site and $131+9\ell$ on the blank. Inside the charged arm the diagonal of the full generator multiplied by 36 is 149 on even and 146 on odd sites. The missing endpoint exchange exactly cancels the extra field cost there. Every off-diagonal neighbour entry is $-18$. The signed word $(1,0,-1,0,1,0,-1,0,1)$ is therefore an exact stationary line with eigenvalue $149/36$. Each active neighbour comparison gives zero mean current. Each even site reports the lower with probability $1/5$. The signed terminal preparation and the [stationary turn](BAND_EDGE.md#independent-station-at-rest) distinguish this word from the incoherent mixture.

The blank has zero internal exchange work. The observed difference and its decomposition are

$$
\omega_\ell=\frac{149-(131+9\ell)}{36}=\frac12-\frac{\ell}{4}.
$$

At $\ell=1$ four other charged lines lie below the blank, with relative frequencies approximately $-0.74364,-0.60176,-0.38093,-0.10348$. The upper stationary word is a selected excitation. Reopen just the first storage exchange at unit gain on the charged input. The amplitude into storage has initial derivative of magnitude $1/(2\sqrt5)$. The calculated storage probability is 0.13781 after six comparisons of the continuing clock. The release restrictions matter.

## Can any sharp reference give the band centre?

On these nine sites the centre is $(149+146)/72$. A blank with sharp integer link readings on this tree and zero material work has energy an integer multiple of $1/36$. Their separation is at least $1/72$, regardless of how the charge is routed. More generally the two alternating cut energies differ by an odd multiple of $1/12$. Their midpoint in units of $1/72$ remains odd after any common field shift in multiples of $1/36$ or any common half-integer exchange shift. [Integer obstruction in Lean](ChargedBand.lean) A nonzero material reference, a superposition with its own energy, a change of meter or a different vacuum requires a separate analysis. [Interacting reference](INTERACTING.md)

## Two and three simultaneous insertions

For the three upper preparations retain the two connecting paths listed in the [replay](empty_arm.py). Initialize their interior sites as uppers and park them. The connected instrument has 135 owners, 134 retained links and 94 closed contacts. No enrolled seam directly joins two of the three local blocks. Each local branch has zero net charge change over the whole block throughout the transfer. Hence every connecting link reads zero and the generator separates on this sector. An [independent incidence solve](test_empty_arm.py) checks all $12^3$ combinations of sharp locations including storage. Exact addition follows from that separation. A coupled apparatus would need its own check.

Start on the blanks. A common coherent control prepares the stationary word in the chosen arms on one alternative and leaves the blanks on the other. The preparation and inverse use calibrated instantaneous transfer and rotation controls. Dwell for $n$ comparisons of the first owner's continuing clock with $h=1/3$ against the neutral hand. Other readers agree on equal counts under the supplied schedule. Undo the pulses and read the control in two quadratures. The complex hand is the product of the stationary amplitudes relative to storage. The calculation propagates the full nine-position operator on each participating arm.

| Storage distances | Predicted difference | Simulated interval, rounded out |
| --- | ---: | ---: |
| 1 | 1/4 | 0.2499995 to 0.2500004 |
| 2 | 0 | −0.0000004 to 0.0000005 |
| 3 | −1/4 | −0.2500005 to −0.2499996 |
| 1, 1 | 1/2 | 0.4999996 to 0.5000005 |
| 1, 1, 1 | 3/4 | 0.7499996 to 0.7500005 |
| 1, 2, 3 | 0 | −0.0000005 to 0.0000005 |

Each of 19 successive doubled delays starting at one uses 32,768 independent simulated binary trials per quadrature per panel. The simultaneous 99% complex radius by Hoeffding is $2\sqrt{\log(4\cdot19\cdot6/0.01)/32768}$. Its arcsine is below $\pi/3$. The single-arm row sums relative to storage are below 2. Thus even three arms at one comparison stay on the principal branch. Compare each next angle to twice the preceding reading, keeping the nearest turn. Invert the last one with the angular error included.

Matching suppliers makes the readings add while varying the supplier even permits a zero sum. Removing the measured storage term isolates the energy of the selected arrangement under the stated local meter. Any common energy per material load still cancels between complete preparations. The all-vacancy region changes load by one, so assigning such an energy to that region requires a separate calibration. This test gives no electron identification or common vacuum for the two bands. [Reproduction](README.md#reproduction)
