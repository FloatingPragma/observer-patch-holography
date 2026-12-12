# A fixed chance to emit on each source count

**The sum over delays is the response to changing how often a source acts.** The probability per count can stay the same at every range. This gives a timing interpretation for a commissioned emitter. It leaves open which rate an unassisted mass would have.

[Pulse readings](readings.json) · [Finite proof](Rate.lean) · [Bounds](rate.py) · [Horizontal limit](AXIS.md)

## A clock prescription without a distance input

Prepare red at A and, on comparison copies, blue. At each of A's last $T$ paired counts before B's release, let A perform the same operation independently with probability $p$. Use a fresh selector and retain both exits each time. An eigencolour survives the order reset. B samples one address of the prepared marker and one gateway, then reads the centre after one free translation interval. Both comparisons start from the same blank. The source is held. These are commissioned contacts on the c6 record clocks.

For a list $L$ of booked times let $f(L)$ be the mean red-minus-blue displacement in a fixed direction, averaging other choices. Before a contact the field cannot distinguish the equal-charge labels, so $f(\emptyset)=0$. The conditional average over any one booking is the no-booking average plus $p$ times the difference between booked and unbooked averages. Iterating gives a polynomial $D_T(p)$ with
$$
 [p]D_T=\sum_{n=1}^T[f(\{n\})-f(\emptyset)]=\sum_{n=1}^T X_n.
$$
The Lean induction permits arbitrary later dynamics. It needs no assumption that successive field disturbances add or that observers erase old radiation. Drawing exactly one time would divide the sum by $T$.

For the homogeneous translation band the velocity commutes with the generator. With the marker at rest before contact, the first displacement also gives the change of velocity in pitches per comparison. This is an impulse. Continuing acceleration would require a physical rule for repeated release and interaction.

## More than one pulse

Each component of the band's group velocity has magnitude at most $3h=1$. The receiver contact preserves the diagonal just before translation. Thus $|f|\le2$ on the plane for arbitrary previous hits. The exactly-one-hit contribution to $D_T/p$ is $(1-p)^{T-1}\sum X_n$. The probability of at least two is at most $\binom{T}{2}p^2$. Hence
$$
 \left|R^2D_T(p)/p-A_T\right|\le (T-1)p|A_T|+R^2T(T-1)p,\qquad
 A_T=R^2\sum_{n=1}^T X_n.
$$
For $T=352$ and an illustrative $p=10^{-15}$ the eight placements all retain the inward sign and the two intervals stay disjoint, with separation above $4.7\times10^{-5}$ in these scaled units. The bound encloses the multi-hit contribution. Numerical errors in the single-hit inputs are separate. This very small probability was chosen to check the estimate. The implied mean shifts are below $10^{-21}$ pitch at range 64. No resolution of that order is claimed.

## What is predicted without a fit?

Take the plane limit and the linear coefficient first. Let the history length increase at fixed range and only then increase horizontal range. For the seven-face receiver, the [axis derivation](AXIS.md) gives
$$
 \lim_{T\to\infty}D_T'(0)=-K/R^2+o(R^{-2}),
 \qquad K=0.0000737316\quad\text{or}\quad 0.0000210908.
$$
The two launches have identical excess single-contact field work, $0.3877863$ in the comparison units. Their strength ratio is about 3.496. The calculation rules out an assignment using that work alone. It leaves the energy of the controller and the inertial mass of a complete source unmeasured. The estimate for multiple hits grows with $T$, so the coefficient limit makes no claim of a steady field at fixed positive $p$. The long-range calculation is analytic. Lean checks the finite rate identity separately.

Run from this directory with NumPy available.

~~~sh
python3 -B -W error rate.py
~~~
