# Can a receiver follow the signal?

[Plan](MOTION_PLAN.md) · [Reader](motion.py) · [Readings](motion.json) · [One-home range](RANGE.md) · [Four missing homes](ERASURE.md)

**Three receivers distinguish the same two preparations. Even a receiver free to move anywhere on the patch loses most of the signal.** This is a result for the [Hinge](../README.md) settlement and free packet law. The final law remains open. The measured quantity is squared packet contrast. Its identification with physical energy is open.

## 2a and 2b · Which side was repaired?

On Level 5 reverse either side 4089–4094 or 4090–4093 of the invariant [field preparation](FIELD.md) around 4095. The law repairs the chosen side. Both launches add one at two neighbouring homes. The two sides are mirror images. The mirror fixes the three receivers below. It exchanges colours 0 and 1 while leaving 2 alone in the contact chart.

Each receiver subtracts the matching three words one rotation away in the same release. The detector pairs are disjoint. They share the preparation and the ordering by complete local triples. Through 32 arrivals the rotated region supplies the background. The patches through 38 contacts around the two centres do not intersect. Each response reaches at most 34 contacts from its centre.

Square the differences and remove the growth by dividing by $9^t$ on triple t. Divide the resulting 96 numbers by their sum. The left template comes from just one release on 14130170. Predict the right template by reflecting the lanes. Reflection preserves the sixfold votes, so on this regular disk it changes the signs by home frames. At any one home and time only one of the two launch endpoints can contribute, by parity. Its frame sign drops out on squaring.

| Receiver | Contacts from 4095 | First difference | Total variation between templates | Share of squared signal over 32 triples |
|---|---:|---:|---:|---:|
| 3895 | 8 | 8 | 0.19835 | 0.30351% |
| 3855 | 16 | 16 | 0.15238 | 0.06336% |
| 4995 | 24 | 24 | 0.10035 | 0.01673% |

On 14130171 and 14130172 both sides gave the predicted exact profiles at all three stations. The twelve decisions survive any one wrong report per group by majority. The [receipt](motion.json) checks all twelve single substitutions. These are repeated measurements under shared controls. A reversed convention at all receivers reverses every decision. The sum of the three squares at each arrival is identical for the two choices. The blank has no signal. Neither flat-control preparation matches either template at any station.

Total variation is half the sum of absolute differences. A nearest-template decision would tolerate an error strictly below half the separation in that metric. The replay uses exact equality with rejection. The last column matters for interpreting noise before normalization. The farthest detector receives only a small fraction of the contrast.

## 2a · Let the detector choose the most favourable position

Allow *any* equal-lane launch on the ten homes within two links of 4095, including linear combinations that the controller might never realize. Centre a ten-home disk anywhere. At each appointment maximize the fraction of total squared contrast inside, allowing the centre and the launch to change. These are upper bounds even for an observer told the best place to look. They concern one copy of the isolated response, without double counting its rotated subtraction.

| Triple | Best fraction for the two actual signals | Optimum for all launch shapes, lower inclusive and upper exclusive |
|---|---:|---:|
| 8 | 0.27217 | 0.6701 to 0.6702 |
| 16 | 0.14380 | 0.4525 to 0.4526 |
| 24 | 0.13504 | 0.3633 to 0.3634 |
| 32 | 0.06996 | 0.2188 to 0.2189 |

To verify the bounds, split the calibration reading into its two parity classes at each even appointment. This gives one unit impulse per class after correcting the source and receiver frames. Translate each to every launch home in its class. In the [regular frame](FIELD.md) only the vertical sign depends on the first coordinate. A translation by $(u,v)$ changes that sign by $(-1)^u$. Along a path from second coordinate j to b the product changes by $(-1)^{u(b-j)}$. This gives the ten columns of the raw response L. All four held-out launches agree word for word with the predicted signed combinations on all four cuts.

The outgoing reflection multiplies squared norm by nine in raw units. Check $L^*L=3\cdot9^t I$ exactly. For a disk D keep its rows $L_D$. The largest fraction in D is the largest eigenvalue of $L_D^*L_D/(3\cdot9^t)$. Check all 1,999 centres through radius 36. Beyond this the disk misses every possible signal. Bound by the trace first, then test strict positive definiteness of the threshold times the identity minus the normalized matrix by integer elimination. At all four cuts the disk at 4095 witnesses the lower bound. An [independent check](test_transport.py) evolves ten basis launches directly and diagonalizes every local matrix.

## 1 · What spreading protects

There is an error correction consequence for the same measured transfer. At triple 32 put $V=L/\sqrt{3\cdot9^{32}}$. Then $V^*V=I$. Let R discard the contrast triples in any k two-contact disks. Even when the disks overlap,
$
\|RVx\|^2\ \ge\ (1-0.2189k)\|x\|^2 .
$
Each discarded disk costs at most its individual upper bound. Thus any four known disk erasures leave the ten real launch coefficients identifiable. Least squares on the retained rows amplifies additive Euclidean error by at most $1/\sqrt{1-4(0.2189)}<2.836$ in these units.

Two *unknown* corrupted disks are correctable in exact arithmetic. Try each possible pair as erasures and keep exact fits. If two fits disagree, the image of their difference must vanish off the union of at most four disks, contradicting the bound. Existence uses the promised error limit. This is a deduction from the certified bound, not a count of simulated errors. It requires the complete remaining contrast and intact chart, signs and calibration. The [four-home experiment](ERASURE.md) asks what can be done without the rotated reference.

## 2a · Can a pulse keep a core over longer regular runs?

**The fraction in any disk of radius $o(t)$ tends to zero, uniformly in its centre, for a fixed finite launch on the regular chart.** This also holds uniformly over normalized shapes on a fixed finite set. The disk may follow any proposed trajectory. On increasingly large spheres apply the result only while the whole propagation region stays inside a regular chart. It is not a late-time limit on a fixed sphere.

Here is a proof for the complete three-lane reading. Divide raw words by $3^t$. Let P copy a scalar equally to the three lanes with factor $1/\sqrt3$. Let S carry the signed words and let $C=2PP^*-I$. The step $U=SC$ is unitary, $S^2=-I$ and $3P^*SP=A$. The span of P and SP applied to scalar fields is invariant, since $UP=SP$ and $U SP=P+(2/3)SP A$. Every launch considered here belongs to it. This restriction matters. Other initial lane data need not disperse.

Group the regular chart into doubled cells and take the spatial Fourier transform, including the frame $(-1)^{a+b}$ of [the field calculation](FIELD.md) for each residue class. On this span the two-step eigenvalues are $e^{\pm i\theta_\pm(k)}$ with
$$
\cos\theta_\pm=1/3\pm(2/9)\sqrt{6-2(\cos k_1+\cos k_2+\cos(k_1-k_2))}.
$$
Indeed $(U-U^{-1})P=(2/3)PA$ and the same identity holds for SP. Square and use the field identity for $A^2$. The isolated coincidences at square roots zero or three have zero area. Elsewhere group repeated eigenvalues into orthogonal projectors.

Weight each doubled cell by its fraction of squared norm after $2n$ triples. Divide the cell address by n. With Fourier convention $e^{-ik\cdot x}$, the characteristic function at u is the integral of the inner product of the transformed wave at k with the one at $k-u/n$, normalized by total power. For distinct phases the corresponding projected vectors become orthogonal as $n$ grows, even with the phase factors. For a phase $\alpha$ the diagonal term converges to $e^{-iu\cdot\nabla\alpha}$ times the initial power in its projector. Bounded convergence applies for a finite launch. Thus the scaled distribution converges to the mixture of the velocities $-\nabla\alpha$ with those weights. Equivalently, on the bounded propagation region these characteristic functions determine all continuous tests by trigonometric approximation. The odd steps have the same limit since one more local reflection and carry moves power at most one contact.

The limit has no point masses. Each phase is real analytic off the isolated points. A velocity constant on a positive-area set would make both derivatives constant throughout that connected domain. To see the analytic step, slice a rectangle with positive-area agreement by parallel lines. A positive measure of slices have accumulating zeros, hence vanish along the slice. Repeat transversely and continue from the rectangle. A periodic single-valued phase with constant gradient is constant, contrary to its displayed cosine.

If a moving disk of sublinear radius retained a fixed fraction, its scaled centres would have a convergent subsequence by finite propagation. Every closed neighbourhood of the limit centre would carry at least that fraction in the limit. This would give an atom. For uniformity over shapes on a fixed support, sum the bounds for an orthonormal launch basis. Its sum bounds the largest fraction by the trace.

This excludes a freely translating core of nonvanishing squared signal from those launches. It leaves spreading modes, later encounters with [corner modes](FIELD_MODES.md), new interactions and other detector observables open. Decoding the source choice establishes none of charge, spin, exchange or rest energy.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.motion
python -B -m pytest -q model/candidate_laws/hinge/packet_clock/test_transport.py
~~~

The [hash convention](FIELD.md#replay) covers the pilot and the complete released book. The individual and array implementations must agree at every arrival.
