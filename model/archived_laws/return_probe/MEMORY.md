# Can a coarse answer preserve a whole plane of preparations?

**2a · Observer measurements.** Use the [same four-word preparation](PLAN.md) on Return Probe. In a separate instrument, a first question asks whether the two filters support the middle outcome along $a$. A second question remeasures that outcome or tests a transverse axis. The first detector releases just one bit. Its answer cannot be changed by the later choice. Both results travel in one compound word, distinguished by the [calibrated actuator](../return_vote/CALIBRATION.md). The experiment tests the memory between those two questions. It measures no duration.

The first axis is the midpoint direction of ports 0 and 1, the positive second coordinate in the port chart. The transverse axis is the midpoint direction of ports 8 and 9, the positive first coordinate. Both half turns permute the actual twelve ports by proper frame changes. This removes the extra rotation about a fivefold axis used in the [earlier comparison](PLAN.md).

## Real repair of two directions

At the first question keep zero as one outcome and join plus and minus as the other. On zero set the two polarizers to $a,-a$. The other outcome has more than one certain preparation. Equalize the two directions with the following rule.

For each signed polarizer $u,v$ let $s_u=a\cdot u$ and $s_v=a\cdot v$. Put
$$
 N=\sqrt{(1+s_u)(1+s_v)},\qquad S=\sqrt{(1-s_u)(1-s_v)} .
$$
Set both axial components to $h=(N-S)/(N+S)$. The transverse components have opposite directions. To choose their unoriented line, take the difference of the two original *unit* transverse directions and normalize it. If the directions coincide use their common perpendicular in the transverse plane. Give each transverse component length $\sqrt{1-h^2}$. These rules preserve the product of the two tangent half-angle radii and the sum of the two bearings. At one pole the result is that pole twice. At opposite poles this branch has probability zero. No native input lies at either of the two chosen poles of the first measurement.

The control instead retains the sign of the successful parallel comparison privately and resets both polarizers to the corresponding pole. Both rules give exactly the same probability for the first bit and repeat that bit with certainty. The transverse experiment distinguishes them.

## Which update follows?

Use the [symmetric representation](../return_vote/QUANTUM.md) only to analyse the operation. In a chart about $a$, write $z_u=\exp(i\theta_u)\sqrt{(1-s_u)/(1+s_u)}$ for the stereographic coordinate and likewise for $v$. The normalized symmetric product is a ray proportional to
$$
 (1,(z_u+z_v)/\sqrt2,z_u z_v)
$$
in the basis of plus, zero and minus. After equalization the two coordinates are $w,-w$. The transverse difference has bearing $(\theta_u+\theta_v)/2+\pi/2$ modulo $\pi$. Its squared radius is $S/N$. Thus $-w^2=z_u z_v$. The new ray is exactly $(1,0,z_u z_v)$. The polar cases follow directly. This reasoning requires preserving the unoriented line. Randomizing it after the first bit would erase the relative phase.

Let $P$ denote the projection onto the two outer coordinates. The [first comparison](PLAN.md) gives the weight of $P$. The repaired polarizers produce the normalized projected ray. Their product with that weight is $P\rho P$ in unnormalized form. The other branch gives $(I-P)\rho(I-P)$. Extension by mixing commutes with the unnormalized operation, so the two maps are completely positive on the represented qutrit and preserve every certain input on their respective ranges. The [sharp update theorem](../../../extra/machine_checked_finite_event_algebras.tex#L488-L516) then has the required property for this question. The control deletes the cross terms between the two outer coordinates. Its repeatability alone would miss this failure.

This is a construction with a supplied balancing mechanism and a restricted public record. The repair acts on physical polarizer directions. It needs the ability to set a new direction, including directions between ports. It is not an update obtained from the unmodified Return Vote journal. No intermediate sign, retry count or discarded question enters the public result. Publishing any of them would require a new effect test.

## Fixed controls

Take all 512 ordinary 20-home bookings 23127001 through 23127512. Run the same preparation with balancing and pole reset, each followed by either the original or the transverse question. Use separate random streams for the two questions. Keep the first stream fixed across arms. Use the same second stream for the two mechanisms. The first bit goes in the sign and the second answer in ports 0, 1 or 2 for plus, minus or zero. Score only the third addition, grouped using the two earlier additions as in the original experiment.

Reject any changed preparation, unmatched first bit, failed repeat or forbidden outcome under the stated law. Require a conditional likelihood factor of 1,000 in each direction on the transverse questions. Repeat the test on the subset of preparations certain of the two-dimensional answer, selected by $v=R_a u$ before reading the outcomes. On those preparations the actual repair must preserve the initial pair up to order. Count missing settings. Use a separate matrix calculation on all 144 prepared pairs. The four follow-ups are matched experiments and provide no independent copies of the preparation. No claim is made for other ranks, for spatial geometry or for the final law.
