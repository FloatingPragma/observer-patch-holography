# Where the colour signal goes on the first return

**C and D can measure the change in the GH preparation from a loss of polarization. G, H and I see exactly the same gain.** This transfer has a definite sign for every matched launch at the first return. The next exchange can reverse it.

[Integer calculation](exchange_form.py) · [Forms and timing](exchange_form.json) · [Native generator replay](test_exchange_form.py) · [Lean inequalities](ColourTransfer.lean) · [Unknown source and gain](colour_modes.md) · [Angular geometry](angular_form.md)

## 2a · Two groups compare one trial

Use the [registered nine holders A through I](spot_metric.json) of Level 202 `level202-r3000`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The address and contact order come from the registration. All signs here are calculated on prepared v4 follow-ups. Use the [three colours and common exterior](rim_shift.md). The blank is a colour. Each holder counts continuing writes including waits. Align cut 1 just before CD and BF. Repeat (CD,BF), (DE,AB), DG, GH, (BC,GI). A pair in parentheses denotes disjoint simultaneous contacts on the prepared guide.

* At cut 1 G and H draw the [four-basis lottery](relay_entropy.md) with distinct labels with probability 2p. The odd probability is p. Use p=1/6, 1/3, 1/2. The two separate colour marginals are identical in all three cases.
* Send a balanced coherent pair. One arm launches the signal colour with unit amplitudes a on ABCDF, the other launches the reference colour with unit amplitudes b on those same sites. Keep their relative phase. Both use the same GH draw. On a new trial at each chosen stop count the sum polarization as +1, the difference as −1 and the third outcome as zero. Never condition on a hit.
* For a set S add the mean signs. Colour phase symmetry leaves only the matching cross term, \(J_S=\mathrm{Re}(b^\dagger K_S(p)a)\). The matrix need only be measured once per setting. For example, compare unit inputs in both arms and shift one by a quarter turn to get the imaginary part. With equal arms the score is the Hermitian quadratic form. The sum over all sites is \(\mathrm{Re}(b^\dagger a)\), since a swap commutes with the total polarization. Thus ABEFGHI can reconstruct CD by subtracting their readings from the calibrated initial total. The two estimates share that calibration and preparation.

On fresh copies the GH parity measurement immediately after the first DG, at cut 4, gives \(s=(p+1/3)/2\). G was independent of the input to D before the contact and the GH mixture is rotation invariant. The effect on that input is scalar by symmetry. The full generator test checks all five matched inputs and their coherences. This identifies a parity probability. A full entropy reading requires the stated parity algebra or the common randomization of the unresolved names.

## The exact finite implication

Let W have the following two rows, specified by their action on a. D at 2 and C at 6 give these amplitudes on the quiet calibration with one common phase reference.

\[
 u=((1+i)a_C+(1-i)a_D)/2,\quad
 v=(2i a_A+(1-i)a_B-2i a_C+2a_D+(1+i)a_F)/4.
\]

These rows are orthonormal. Contracting the initial GH lottery \(((1+p)I+(1-3p)\,\mathrm{Swap})/12\) after evolving the two arms gives matrices affine in p. At both 11 and 12,

\[
 -K'_{CD}= K'_{GHI}=
 W^\dagger\begin{pmatrix}13&7-i\\7+i&20\end{pmatrix}W/256.
\]

For a=b the loss per unit p is at least \((|u|^2+|v|^2)/32\), vanishing exactly when both are zero. For different arms the same matrix predicts a signed cross term of either sign. Each matched pilot or difference of two pilots gives one real comparison in units of 1/256. The individual modes give 13 and 20. Normalized sums minus differences give 14 and, with the second mode multiplied by i, 2. [Lean](ColourTransfer.lean) proves uniqueness within this two-mode Hermitian family and the lower bound. The [propagation](exchange_form.py) establishes its support and entries independently.

The calculation propagates Gaussian integers with one denominator doubling per gate. The common electric phase cancels. Each input column has norm one before scaling, so each contracted real or imaginary product over nine GH words is bounded by nine squared denominators. The check of 72 squared denominators covers the sums and the factor three before conversion to exact rational arithmetic. The endpoint p=1 checks matrix positivity algebraically and lies outside the separable lottery. A second implementation exponentiates all nine native inventory blocks and recombines the 36 product inputs. It agrees with every site's coefficients within \(2\times10^{-14}\) at the three physical settings.

## Timing and controls

At 8, G, H and I have derivative traces −3/32, 3/16 and −3/32. Their entire summed derivative vanishes. GHI acquires the opposite of D's loss at 9 and retains it through 13. At 11 only D carries the change on CD. By 12 it is split between both. No measured change occurs at ABEF on these stops through 12.

On the reserved equal launch \((-1,1,-1,0,1)/2\), the GHI slope is 17/2048 at 9 through 13 and −1939/262144 at 14. The endpoint mean differences are one third of these numbers. Absolute errors below .0012 on each pooled endpoint suffice to separate both from zero with exact dial calibration. This is a receiver and timing restriction on a colour transfer. No rest energy or proper distance follows from the conservation law alone.
