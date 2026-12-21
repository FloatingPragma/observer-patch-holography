# Can a finite field keep the same contact probabilities?

Homes 0, 79 and 40 can tell Unison Ring from Unison Spindle by
their electric meters. In exact arithmetic even a complete record
of paths, loop angles and hand signs cannot tell them apart.
Ring bounds the central part of the electric cost on any fixed
sphere. The final law remains open.

## 1 · Substrate

[Unison Reserve](../unison_reserve/README.md) changes the chances
of moving. [Ring](law.py) keeps Spindle's fair comparison, strict
repair, link, hand and consent. The two opening meters at each
edge have the same shift. Their difference keeps a fresh fair sign
conditional on earlier reports. Hence every supported finite load
history retains its probability and the settlement argument is
unchanged.

An electric generator is a choice of how many turns to include in a
given rotation. Put \(Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)\)
and \(h=1/3\). The least positive common period for drift along
that direction is \(p=12\pi/h=36\pi\). Indeed \(hp\) must be a
multiple of both \(6\pi\) and \(4\pi\). Since \(Y\) commutes
with every allowed block generator, adding \(pY\) leaves the
whole link turn unchanged. It changes the central electric reading
by \(p\).

Let \(C\) record signed edges around each corner and \(d\) be
the diagonal matrix of ring lengths. Write \(y\) for the central
reading just after the [Spindle kick](../unison_loom/connection.py).
Each corner computes one integer from its own five or six edges.
Round to nearest, breaking ties to even.
\[
 m=\mathrm{round}\big(d^{-1} C^T y/(2p)\big),\quad
 k=Cm,\quad c'=y-pk.
\]
At edge \(e\) subtract \(p k_e Y\) from the full electric
generator before drift. Each endpoint can check the two
neighbouring ring contributions. A change of ring orientation
reverses both signs. The signed sum at every home is unchanged
because each ring enters and leaves together. The subtraction is
central, so the traceless blocks are unaffected.

### Why the bound holds for every history

First, \(p\,d_a m_a^2\le m_a(C^Ty)_a\) by rounding. Each edge has
two ends in the corner graph, hence \(\|Cm\|^2\le 2m^Tdm\).
Expanding the square proves \(\|c'\|^2\le\|y\|^2\).

More is needed to rule out slow growth. Let \(D\) be home by
edge incidence. On a closed triangulated sphere
\(\ker D=\operatorname{im} C\). Inclusion follows from the ring
identity and the dimensions agree by connectivity of both
graphs and Euler's formula. Denote orthogonal projection onto
this space by \(Q\). Nearest rounding gives
\[
 c'=(I-\tfrac12 Cd^{-1}C^T)y-pC\epsilon,
 \qquad |\epsilon_a|\le1/2 .
\]
On that space the operator in parentheses has norm
\(\rho=1-\lambda/2<1\), where \(\lambda\) is the smallest positive
eigenvalue of \(Cd^{-1}C^T\). The upper bound two on its spectrum
follows from the same two-end inequality.

For \(n\) homes, \(b\) edges and \(v\) corners the
[unitary force bound](../unison_spindle/circuit_work/README.md)
gives \(\|y-c\|\le(1+2\cdot4.8/5)\sqrt b\). Each edge of
\(C\epsilon\) has magnitude at most one. From a zero start,
\[
 \|Qc\|\le\frac{(2.92\rho+p)\sqrt b}{1-\rho}.
\]
The remaining component is bounded by \(2\sqrt n/\sigma\),
where \(\sigma\) is the least positive singular value of \(D\),
because \(Dc\) is the change of the home loads since opening.
Thus the central electric cost \(\|c\|^2/12\) is bounded
independently of the number of transfers. The estimate depends
on the sphere. It gives no bound on all traceless components.

### What can tell the laws apart?

Use the same input randomness as a calculation on the two laws.
At each step their electric generators differ by integer periods
on rings. The gradients agree since their links agree. The two
offers change together, so both the comparison and the pulse from
their contrast agree. The next drift agrees by periodicity and
the hands see the same inputs. Induction includes the delivery
signs. Marginalizing out the common inputs gives equality in
distribution on that restricted set of observations. Absolute
electric readings and commitments to them are outside the set.

## 2a · Observer measurements and effective quantum fields

Use all [16 bookings](../unison_spindle/circuit_work/README.md)
on Level 1, plus both directions and their holds at 256 turns,
seeds 31100256 and 31101256. The [release](release.py) checks
both orders of disjoint operations. It keeps records separate
for the two laws. [Two measurements](read.py) use the deliveries.

* Homes 0 and 79 withhold the four signed electric readings.
  Subtract the final measured sum from the prediction made with
  the two endpoint loops and the recorded gains. Divide by \(p\).
  Keep every integer within 1.96 standard errors.
* Home 40 uses each closing and opening separately. On each edge
  subtract the closing from the opening plus recorded gain minus
  measured loop kick. This estimates \(p k_e\) with variance
  \(6+(39/25)\sum_a(2C_{ea}/d_a)^2\). The conditional Gaussian
  errors come from the supplied meter calibration. The 95% bands
  use a Bonferroni correction across every contact and report
  in that release. They resolve a unique integer throughout.
  Sum along the walk and over the prescribed turns.

The tests share records. The following are the four releases
with a change. The first index counts active writes starting at
zero. Changed contacts count nonzero corrections across the
whole release.

| Seed | First index | Changed contacts | Walk before correction | Walk reading | Error of difference | Periods from both tests |
| --- | --- | --- | --- | --- | --- | --- |
| 31100128 | 109 | 5 | 515.78 | 395.30 | 8.36 | 1 |
| 31101128 | 107 | 5 | 503.11 | 388.89 | 8.36 | 1 |
| 31100256 | 109 | 43 | 1026.13 | 677.64 | 11.57 | 3 |
| 31101256 | 109 | 39 | 1007.04 | 667.21 | 11.57 | 3 |

Both tests return only zero on every other release including all
20 Spindle controls. The [audit](audit.py) reconstructs the
integer differences independently from directed triangle sides.
At the first change in 31100128 the closing meter estimates the
central cost removed as \(5447.78\) with standard error \(73.00\).
For a resolved vector \(k\) the estimator is
\(p k^T c'_{\rm read}/6+p^2\|k\|^2/12\), with nominal noise
\(p\sqrt{3}\|k\|/6\) for fixed correct integers. The meter
measures a loss. It does not measure a destination for that work.

### Numerical control

The paired calculation verifies the first change against the
Spindle closing and next opening within \(10^{-10}\).
On the two 128-turn bookings all hand signs agree. On the
256-turn bookings the ordinary floating point implementations
differ on 42 and 64 signs. Their maximum loop reading differences
reach 3.59 and 3.27. Long floating point paths do not warrant a
claim of agreement based only on short prefixes.

[An independent representation](lift.py) stores whole turns in an
integer array for each law. Each program computes its own force
and carries its own remainder into the exponential. On the four
fresh pairs, the loop readings and hand signs agree byte for byte
within each pair. The electric readings differ by the accumulated
periods within \(2\cdot10^{-10}\). Both walk tests retain 1, 1, 3,
3 periods. At seed 31100256 the count changes from 43 to 39.
Keep both results. The total on this walk is more reproducible
than the list of individual corrections.

## 2b · Emergent consensus universe

The shared records distinguish the central costs. No motion or
hand comparison can pick one of those costs in the ideal laws.
A measured exchange with an independent body and apparatus
would have to account for the removed work. The bounded component
alone supplies neither conserved total energy nor a calibrated
duration, recoil, gravity or species identification.

## Replay

Use the [Collider environment](../unison_loom/circuit_work/README.md#replay-both-laws)
and its paired archive in `out`. Choose fresh output directories.

```sh
python -m model.candidate_laws.unison_ring.release wind out/spindle "$LDC"
python -m model.candidate_laws.unison_ring.audit wind out/spindle
python -m model.candidate_laws.unison_ring.lift lift "$LDC"
```

| Manifest | SHA-256 |
| --- | --- |
| Ring | `7255fe9d4194bf6dd545cf92e987d26a9d2f7fef6d3ff30ae51c2f5e9eab9f0d` |
| Spindle | `b73fef04009b58252de54733ee507bbb430c8ca859990aa29594442dbb6adba1` |
| Ring with integer turns | `6f2debbaa1926430366d779c16951d742cbcaedf8434d8ef6e943d5dbd36050a` |
| Spindle with integer turns | `bdf1e29c3a211bb00a102001aef3e22aea59fdfb531ff280dd91becaa75295d9` |
