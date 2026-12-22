# Can a neutral clock predict a charged transition?

**2a · Observer measurements.** Home A compares a charged
transfer with a reference in which both endpoints keep
their first spin free to change parity. The resulting line
is above both the [preparation work](../WORK.md) and the
neutral [precession frequency](HANDS.md). With both spins
free a second comparison distinguishes two charge rules.

These are calculated signs and error bounds on the
[deposited wiring](../README.md). In the field clock report,
read the spectrum and partners entries. At the stronger
interaction the first comparison gives these intervals
for the sum of addition and removal at A. The tick belongs
to A in each experiment.

| Level | A | B | Third home | Radians per tick | Per neutral precession radian |
| --- | ---: | ---: | ---: | --- | --- |
| 1 | 16 | 17 | 15 | 0.946329 to 0.946623 | 1.017058 to 1.017373 |
| 2 | 64 | 65 | 51 | 0.949632 to 0.949925 | 1.017116 to 1.017430 |
| 3 | 256 | 257 | 195 | 0.956399 to 0.956692 | 1.017236 to 1.017548 |
| 4 | 1024 | 1025 | 771 | 0.968325 to 0.968619 | 1.017448 to 1.017756 |

## Two arms, one comparison

Start with the settled word. On each direction of the
[three-home comparison](../../settling/individual/README.md)
prepare two coherent arms of equal amplitude. An isolated
two-valued flag marks the arms. The reference keeps one
occupation in slot 6 at each endpoint. Each can turn
between its ordinary and flipped basis vectors. Launch
each in $(\cos 0.10,-\sin 0.10)$. The angle uses pilot
calculations. No eigenvector goes into the preparation.

The other arm transfers the occupation from one endpoint
to the other. It leaves a vacancy and a double occupation.
The electric branch carries the compensating flux along the
path. The global control keeps the flux zero. Both conserve
the integer matter charge. A supplied check accepts the
whole direct sum of these sectors, without reading which
arm. The flag prevents the Hamiltonian from exchanging the
arms. The coherent launch and joint readout are supplied
operations that include the appropriate link changes.
They require control across the path.

At a booked delay read $X$ or $-Y$ between the two launch
vectors including their flags. Orthogonal outcomes and
failed checks score zero. The [calculation](spectrum.py)
keeps the full reference evolution. For $k$ ticks the two
means as a complex number are

$$
 Z_k=e^{ikP_{xy}}
 \langle v|e^{-ikH_x}|v\rangle
 \langle v|e^{-ikH_y}|v\rangle .
$$

Here $P_{xy}$ is the diagonal transfer phase including its
field cost. Neither this phase nor the reference matrices
enter the line fit. The endpoint homes have no direct
contact. At fixed occupation a hop can contribute only
through the return exchange. This leaves the two independent
[spin matrices](HANDS.md) and a scalar on the charged arm.

## Separate work from a stationary line

Each factor has two frequencies. The lower eigenvalue
is $(D-\Omega)/2$. The leading phase per tick is therefore

$$
 L_{xy}=P_{xy}+(\Omega_x-D_x+\Omega_y-D_y)/2.
$$

For half diagonal difference $z$ and transverse element $u$
the lower state has tilt $\alpha=\mathrm{atan2}(u,z)/2$.
The product of $\cos^2(\alpha-0.10)$ over the endpoints
gives the leading weight $w$. Replacing all frequencies
by the leading one changes either sign by at most $2(1-w)$
at **any** delay. The program checks this bound plus twice
the [finite check error](../DETECTION.md) and a numerical
allowance of $10^{-8}$ against 0.05. It rejects a poorly
aligned launch.

Use the [phase reader](../../settling/phase.py) on both
signs at powers of two through 4096 ticks. Allow 0.07 per
sign including sampling error 0.02. Check the first turn
for every launch and keep the interval enclosing every
compatible fit. Each route also has six diagonal controls
through $2^{20}$ ticks. Those controls measure the field
cost, including the [mutual correction](../WORK.md).
They use the charged arm with the same held occupations.
The free spins are in the zero-field reference only.

After subtraction each direction has a removal contribution
at its start and an addition contribution at its end. Both
gain half of the local precession correction. Use five
directions to infer the three sums. Reserve the sixth
direction for a prediction. Independently of these six
transfers, the neutral clock at A predicts the first sum

$$
 L_A=\Omega_A+(C_A+C_{Z,A})/4 .
$$

This follows by adding $\Omega_A-D_A$ to the preparation
work. The equality uses the common weak mixing and spin
transport of slots 6 and 8. Six neutral comparisons through
$2^{30}$ ticks complete a budget of 2040 means. With 64596
independent copies per mean the joint sampling risk is
at most 0.01 for the declared comparison. All calibrations
use the diagonal instrument. The released spins use
$2^{72}$ checks per exposure.

## What changes the result?

* Changing the tick and reversing the settled counter
  preserves the ratio within each level. The four levels
  differ. A constant ratio across refinements remains a
  separate hypothesis.
* A local term proportional to signed charge cancels along
  every transfer. Adding 0.01 times the squared excess
  charge changes each phase by $18(0.01)t_A$. The neutral
  prediction fails while all six paths remain available.
* The [tests](test_spectrum.py) use occupied Wilson
  determinants and direct matrix exponentiation, add
  opposite errors to the signs, and give the reader a
  mixture with two equally strong separated lines.
  It rejects that mixture.
* The single-spin sum agrees between electric and global
  transport at fixed coupling. Letting the [other spin
  move](PARTNERS.md) separates the rules. Both comparisons
  keep the endpoints and background fixed. Establishing
  a particle rest energy requires a corresponding spectral
  feature in a moving sector with independently measured
  momentum, persistence and clock calibration.
