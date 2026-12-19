# Can two neighbouring rings replace a distant return path?

**1 · They can carry the phase history.** A hand can recover
the central part of its link turn from past transfers on that
seam and the force history of the two adjacent rings. In
contrast, an instantaneous correction using only accumulated
turns and transfers, required to preserve every turn and give
a divergence-free return current, needs at least **472 of the
480 seams** for each output on the L2 layout.

**2a · The meters constrain the reverse response.** The
projected return at strength \(5/6\) would disturb electric
and loop readings by more than home 0 and home 319 see on
the four 320-home Unison Loom spheres. The comparison allows
arbitrary loop means obeying the stated increment law. A
smaller response or another memory rule can escape this test.

[Local reader](ring_memory.py) · [Local identity in Lean](RingMemory.lean) · [Reverse test](ring_impulse.py)
· [Checks](test_ring_impulse.py) · [Field interval](METER_HAND.md)
· [Direct impulse](HAND_RECOIL.md) · [Projection](HAND_SOURCE.md)

## Local reconstruction with memory

Use the [same preparations, deliveries, calibration and reference](METER_HAND.md#which-part-of-the-prediction-comes-from-a-field-calculation).
Write \(h=1/3\), \(B=CM^{-1}\), \(M_{aa}=\deg(a)/6\), with C
the signed ring boundaries. Let g be the true loop combination
measured by z in the [electric balance](BALANCE.md). The
electric signal starts at zero and changes by \(f_j-hBg_j\).
The central link turn after t writes is therefore
\[
 \Theta_t=b_t+C a_t,\quad
 b_t=h\sum_{j=1}^t(t+1-j)f_j,\quad
 a_t=-h^2 M^{-1}\sum_{j=1}^t(t+1-j)g_j .
\]
Each report updates a running sum and its sum. A seam uses
only its own b and the two incident entries of a. This is
an identity on the force signals. Substituting noisy reports
has a calculable cost. Replacing the return gate by this
memory leaves the derivative in the current angle zero
when past inputs are fixed. Varying those earlier inputs
does change the result. A reciprocal dynamics for the
memory would have to account for that response.

**Two forecasts from actual meters.** On each sign with
one crossing after the first write, keep the calibrated
coefficient \(Z_i\) in the [hand comparison](METER_HAND.md).
Predict its extra turn by either of two local estimates.

* Sum the electric averages on this seam. Multiply by
  \(5/18\) and orient along the crossing. The variance after
  t earlier writes is \((5/18)^2(3/2)t\).
* Insert z in the memory above. Multiply the resulting angle
  by \(5/6\) and orient it. For seam s the variance is
  \((5h^2/6)^2(39/25)\sum_a B_{sa}^2\sum_{j=1}^t j^2\).

For each estimate x of variance v use \(Z_i e^{-ix-v/2}\)
as the interference coefficient with the fixed L1 clock.
This choice reduces contrast as uncertainty grows. It is
a forecast, with no prior over the true field needed for
scoring. The **central estimate** uses local records. The
remaining calibrated rotations can depend on distant settings.

| Selection | Signs | Meter | Gain over transfers alone | Gain over frozen centre |
|---|---:|---|---:|---:|
| All | 3,740 | Electric | 319.73 | 176.99 |
| All | 3,740 | Two rings | 251.10 | 108.37 |
| Surviving charge | 1,051 | Electric | 114.39 | 68.57 |
| Surviving charge | 1,051 | Two rings | 89.37 | 43.56 |

Each entry bounds the log probability gain in nats from
below. Controls retain only b or freeze the central turn
at initialization. They have a free common hand rate.
Use 4,096 equal angular bins and the [log tangent
bound](CHARGE_CLOCK.md) separately at each age, summing
their upper bounds in each bin. Allow \(10^{-7}\) nats
for arithmetic. Condition on the measured field reports
and settings. Under a control, the expected probability
ratio of either forecast to the true sign law is at most
one. Shared field errors between signs are then fixed.
The selection uses the order of exchanges and survival,
independently of measured signs.

## Why an instantaneous correction needs distant seams

Let \(D\) take outward sums and Q project orthogonally
onto \(\ker D\). Consider a differentiable map
\(F(\Theta,b)\) of the real accumulated turns and the
transfer contribution. It must return the actual turns on
all admitted inputs. Require \(D(\partial_\Theta F)^T=0\),
so a current paired with any output has zero divergence at
fixed b. This applies to the turn itself. Equality of just
one analyser probability is weaker.

**Does Loom supply enough distinct turns?** At the first
update the pulse vector x consists of independent continuous
contrasts. Within a fixed open sign chamber the load gains
and b are fixed. At zero contrast every link is the
identity. The derivative of g there is \(C^T\). Indeed
each port generator has triplet trace i and doublet trace
\(-i\), giving \((2+3)/5=1\) along the ring direction.
Thus the derivative of \(\Theta_1-b_1\) is
\(-h^2 CM^{-1}C^T\). It has full rank on \(\ker D\).
The connected sphere has one redundant ring and
\(\#\mathrm{rings}-1=\#\mathrm{seams}-\#\mathrm{homes}+1\).

By continuity the rank persists near zero, including small
interior points of every strict sign chamber. For chambers
allowing a second write, at such points the attainable turns
contain a relatively open set of \(b+\ker D\). This uses
the continuous preparation law and the local derivative
of the calibrated map. No zero-probability comparator tie
is needed. Hence the derivative must equal the identity on
\(\ker D\). The return condition kills gradients, so
\(\partial_\Theta F=Q\) there. This includes nonlinear
rules. Additional inputs such as the initial pulse values,
earlier loop forces or independent reference variables
change the problem.

**Exact support certificate.** Delete one column of C to
give U. Form \(Q=U(U^TU)^{-1}U^T\) modulo 1,000,003. Each
successful pivot is a unit. A nonzero residue proves a
nonzero rational entry. Distances below count steps to a
seam sharing a ring. For every row at least one certified
entry attains the largest possible distance from that seam.

| Layout | Seams | Certified entries per row | Maximum distance by row |
|---|---:|---:|---|
| L1 | 120 | 116 | 60 at 5, 60 at 6 |
| L2 | 480 | 472 or 480 | 420 at 11, 60 at 12 |

The [tests](test_meter_hand.py) reverse orientations, omit
a different column, repeat with modulus 999,983 and check
both annihilation of gradients and identity on boundaries.
These are layout distances. They supply no speed or physical
distance between observers.

## Does the projected impulse occur?

Use all 362 active writes through the actual L2 stops.
Take the [independent reset comparison](HAND_RECOIL.md)
with the same block bit through each crossing of a hand
in a write. Ignore sign values. Let \(R_j\) have a row
per moving hand giving its signed path. Its columns
sum to zero because every crossing exchanges two hands.
Use independent fair signs \(\xi\) in place of bits, with
bit \((1+\xi)/2\). Test the alternative

\[
 e_j-e_{j-1}=f_j-hBg_j+\lambda Q R_j^T\xi_j/2 .
\]

This preserves every charge sum. The loop means can respond
to earlier impulses. Require the same independent additive
errors on electric and loop reports. The contrast choices,
transfer masks and stops remain independent of these errors
and the added bits. This is a marginal comparison. It
does not assign simultaneous sharp blocks and interference
outcomes to the original hands.

**Remove every loop mean.** Project the electric difference
minus f plus \(hBz\) onto the nonzero left singular modes of
B. The true field and g cancel identically. Keep consecutive
writes together up to 512 moving hands per block. Inside a
block use the average of each closing and next opening.
At a boundary give the earlier block the closing and the
later one the opening. Use exact zero at initialization.
All writes enter. No detector noise is used in two blocks.

For a mode of singular value s the residual covariance
from errors alone is
\[
 \Sigma_s=\Delta\,\mathrm{diag}(v)\Delta^T+
                 (39/25)h^2s^2 I ,
\]
where \(\Delta\) takes successive differences and v contains
0, \(3/2\) or 3 for the known opening, paired or single
reports. Stack modes and writes to get the residual
\(r=\lambda A\xi+\epsilon\), where A maps the bit signs
by the projected paths above and \(\epsilon\) has covariance
\(\Sigma\). Conditional on the design, \(\epsilon\) is
independent centred Gaussian. Define
\(z_*=A^T\Sigma^{-1}r,\ N=A^T\Sigma^{-1}A\).
Then \(z_*|\xi\) has mean \(\lambda N\xi\) and covariance N.

**Finite lower-tail bound.** For \(T=\|z_*\|^2\), \(a=1/4\),
\(G=I+2aN\), \(J=2a\lambda^2N G^{-1}N\), completing
the Gaussian square on each eigenmode gives
\[
 \mathbb E[e^{-aT}\mid\xi]=\det(G)^{-1/2}
                  \exp(-\xi^T J\xi/2).
\]
Separate the constant diagonal contribution. With
\(O=J-\mathrm{diag}(J)\), replace one fair sign at a time
by a standard normal. The remaining exponent is linear
in that sign and \(\cosh u\le\exp(u^2/2)\). Each
replacement bounds the expectation above. Cholesky checks
\(I+O>0\). Integrating the normals gives the additional
factor \(\det(I+O)^{-1/2}\). Markov's inequality bounds
the probability of a sum of T at most the recorded sum
by \(e^{-L}\), where

\[
 L=\sum_{\rm blocks}
 \left[-aT+\tfrac12\{\log\det G+\mathrm{tr}J+
                             \log\det(I+O)\}\right].
\]

The exact conditional moment decreases with \(|\lambda|\)
since J is positive semidefinite and scales as \(\lambda^2\).
A bound at one magnitude covers the entire larger tail.
This argument needs no monotonicity of the determinant
bound itself.

| Panel | Moving hands | Blocks | L at 0 | 0.5 | 0.6 | 0.7 | 5/6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| L2 | 8,984 | 20 | −0.91 | 4.76 | 7.25 | 10.17 | 14.74 |
| Without 6093 | 6,201 | 14 | 2.49 | 6.37 | 8.06 | 10.06 | 13.18 |

Use the [comparison allowance](METER_HAND.md#a-test-allowing-every-unknown-signal-in-the-stated-class)
of \(\log 2000\) with \(10^{-6}\) numerical margin.
Both panels exclude \(|\lambda|\ge0.7\). The full panel
leaves 0.6 open. The [checks](test_ring_impulse.py) use
a direct covariance in observation space and enumerate
all reset strings on a short example. The archive has been
explored, including other block sizes and test statistics.

**2b · What remains tied.** The hand is sensitive to
transport. A rule using local memory can reproduce its
turn. These measurements do not identify a unique action,
show which system pays for a reset, or measure a rest
energy. The impulse restriction applies to the stated
exchange and independent noise, including the projected
current. It gives no particle name, proper duration or
claim of free motion in three dimensions. Unison Loom
remains a candidate. The final law is open.

~~~sh
python -B -m model.candidate_laws.unison_loom.ring_memory
python -B -m model.candidate_laws.unison_loom.ring_impulse
python -B -m pytest -q model/candidate_laws/unison_loom/test_ring_impulse.py
~~~
