# Which energy can a light observer measure?

[Joint record theorem](README.md) · [Seven preparations and four signed means per pulse](readings.json) · [Optical transfer derivation](../../../../row_27/phase_source/stationary/README.md)

## Why one weak field can miss the source

On a rim edge $e$ write $x_{e1}$ and $x_{e4}$ for its two exchange readings. In a real preparation a weak incident electric loop gives a phase $q\phi_e$ in the interference term from a swap of magnitude $q$. The outgoing write supplies another factor $q$. Thus the derivative of the magnetic mean with respect to the incident amplitude depends on the source through

$$
 Z_e=x_{e1}+16x_{e4}.
$$

This holds for a single balanced exchange and for the first derivative at zero material exposure when all contacts exchange. For the latter, superpose the single-insertion currents, including free propagation on both sides. A word with no input partner contributes no interference. A common charge displacement supplied before the experiment, or tours applying the same signed displacement on all four arms of both contributing pairs at that edge, gives this result for any launch and any linear combination of terminal magnetic means. A transmitter that treats the vacancy and the lower differently can distinguish the two pairs by design. The separate longitudinal energies of the ten alternatives agree. Terms quadratic in the material exposure or higher than linear in incident amplitude are outside that last statement.

Here is an exact ambiguity using real stationary mixtures of the reduced material generator. Write $X_q$ for the symmetric hopping matrix with off-diagonal elements $F_q$ on links of type $q$ and zero elsewhere. Set $C=X_1+X_4=-2B$. For $s=1,16$ take
$$
 D_s=C^3-C\frac{\operatorname{tr}(C^3(X_1+sX_4))}{\operatorname{tr}(C(X_1+sX_4))},
 \qquad \rho_s=(I+D_s/(2\|D_s\|))/10 .
$$
Each perturbation commutes with $B$ and has zero diagonal by bipartiteness. Positivity follows from the operator norm. If $a=F_1$ and $b=F_4$, the two inner products with $X_1,X_4$, divided by ten, are $(a^2,b^2)$ for $C$ and $(a^2(a^2+2b^2),b^2(b^2+2a^2))$ for $C^3$. Count the three-step walks ending one link away. Their determinant $a^2 b^2(a^2-b^2)$ is nonzero by the unit meter and $b=a^{16}$. Rotation makes every edge contribute the same pair of means.

* At $s=1$ the energy stays at 52 but the summed weak coefficient becomes 0.13295614.
* At $s=16$ every $Z_e$ vanishes as at the incoherent reference. Energy rises to 52.00835461. The five binary records therefore gain 0.00338750 nats of modular charge. The local charge populations and the input field marginal agree exactly with the reference.

These are prepared alternatives. The statement about their stationarity concerns the reduced dynamics and arbitrary waits with material parked. The [finite release](../RELEASE.md) bounds the error for a specified duration of continued exchanges. This is an exclusion for the weak optical reader just defined. It does not preclude a different geometric record.

## Read two echoes

In cyclic seam order use the five satellite faces 5, 155, 291, 427 and 3, free of source owners. Each setting uses its own port to send and receive. From the owner just before the chosen seam take the route in the receipt, circle the outside face once or twice and return on the reversed approach. Reverse the tour for the opposite optical sign. These booked exchanges restore all stocks. The program verifies the net signed write for every opening. The sender carries a colour on both alternatives of each resonant pair. On the other alternatives the loop strength can differ. Those alternatives have no interference partner for this exchange and their unscattered field is removed using a parked copy. Nothing is conditioned on the sender's charge.

Wait eight c2 advances from the pulse, apply $(I+iS_e)/\sqrt{2}$ on the chosen seam or leave it parked, and read the mean magnetic field at the port after eight more advances. Use the port's own field comparisons. A unit seam write in a separate pilot gives the signed field $g_e$ at eight, of magnitude 0.15420862. Reciprocity gives a returned loop phase of $n q g_e/18$ where $n$ counts turns and 18 is the supplied c4 action unit. The external observer needs only its pilot and four readings at each strength,
$$
 Y_e(n)=\tfrac12[(B_{+,\rm gate}-B_{+,\rm park})-(B_{-,\rm gate}-B_{-,\rm park})]
 = \sum_{q=1,4} \frac{qg_e}2 \sin(nqg_e/18) x_{eq}.
$$
The drive-independent mean write cancels. The imaginary part of the initial coherence is even in the drive and cancels too. The replay computes each pair's coefficient by evolving both coherent field arms, calculating terminal probabilities and propagating the added signed current. A different calculation uses the two pilot rows to invert the four readings. No energetic measurement enters that inverse.

For $u=g_e/18$ the two-row determinant is $2g_e^2\sin u\sin(4u)(\cos(4u)-\cos u)$, about $-7.68\times10^{-9}$. The largest absolute row sum of the inverse is below $4.13\times10^6$. Two strengths are enough and one scalar cannot resolve arbitrary mixtures of the two contributions when its weights differ. The [Lean check](Records.lean) proves the two-by-two inversion. A linear extrapolation in optical amplitude would erase its determinant.

The receipt stores the four magnetic means and the pilots in units of $10^{-13}$. Rounding the four means gives at most $10^{-13}$ error per contrast. Each coefficient has pilot derivative at most $2q^2 |g|/18 <0.276$ for these strengths. The sum of absolute exchange readings on an edge is at most one by positivity and disjoint pairs. Allow $2\times10^{-13}$ in each input to the inverse for combined bin errors and numerical reporting. That gives below $0.000005$ exchange units in the recovered total energy. These are simulated expectation values conditional on the c5 calculation, exact settings and pilot. A laboratory measurement would have to resolve the small difference against detector noise. Echo strength here measures internal work. These readings have no interpretation as a proper propagation delay without an independent clock and ruler.

## Change the sender instead

There is a more sensitive reader if the transmitter may depend on the source. Use a single turn and switch from the adjacent colour to the owner opposite the seam. The code checks the alternative routes on every opening. In both alternatives of the one-unit exchange the opposite owner carries the lower. In the four-unit exchange it holds the vacancy. The second row now reads $(-g_e\sin(3g_e/18)/2,0)$. Together with the first ordinary row this reduces the maximum inverse row sum from over four million to below 505. Even the two slopes at zero illumination separate the currents, with relative weights $(1,16)$ and $(-3,0)$. The stored opposite readings are signed contrasts rounded to the same precision.

This method borrows a label of the source to set the pulse. It measures which process supplies the energy. It cannot be used as evidence for a change of path seen by a common independent beam.
