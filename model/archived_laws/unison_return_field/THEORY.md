# Can a repaired signal have a common rest frequency?

This is a candidate with a classical wave memory. Both versions use
the ternary and mesh services of Spindle or Loom. The final law is open.

## 1 · Substrate

Each home has three outer slots and a pair of local returns. Let B
average the five entries and let J replicate a value in all five.
The norm divides the sum of squares by five, so J is the adjoint
of B. Let C = 2JB − I. The assignment of the inputs is a choice.
There is a restricted reason for using this particular reflection.
A real linear comparison commuting with every permutation has constant
diagonal entries and constant entries off the diagonal. Preserving
the sum fixes its action on the common line. Preserving the norm
leaves just the two signs on differences. The positive one makes
no comparison. The other gives C. This argument imposes full
permutation symmetry only on the comparison, before routing.

The shift S exchanges the outer slots across an edge and multiplies
by an oriented unit phase. It exchanges the local pair with phases
exp(±iθ). The latter use the relative free turn of a transverse
and axial triplet ray on the existing hand. Loom has θ = 0.
The two inner slots are a choice of memory and carry no claim
about a gauge doublet. A reciprocal unitary on just one inner
slot has only the phases ±1 if it must square to identity.
Two slots suffice to vary their common contribution continuously
under that requirement.

Write y for the input slots and x = By. Each step applies SC.
Both C and S are self-adjoint involutions. The launch uses J
of the signed deviations in the actual opening. Neither a
momentum nor a mass appears in this service.

## 2a · Observer measurements and effective quantum fields

On the free links S is constant. Put D = BSJ. Then
x_1 = D x_0 and x_{t+1} = 2D x_t − x_{t−1}, since
B S y_t = B C y_{t−1} = x_{t−1}. In terms of the adjacency
A measured by reciprocal challenges,

    D = (A + 2 cos(θ) I)/5
    cos(ω) = (λ + 2 cos(θ))/5
    4 sin²(ω/2) = 2(3 − λ)/5 + 4(1 − cos θ)/5.

The solution on a mode of A with eigenvalue λ is cos(tω)
times its launch. We report the principal branch in [0,π].
For the constant reading λ = 3. This gives ω₀ = 0.3288630
radian per echo tick on the Spindle version and zero on Loom.
The coefficient of the local restoring force in the second
difference equation is 0.1071797 on Spindle. The square root
0.3273831 differs from the angular frequency. Both are in
instrument units. A change of angular units does not alone give
a particle energy. The same frequency occurs at arbitrarily
different wave powers.

The forecast uses the first two measured frames in each mode.
An initial error in either contributes at most k or k−1 times
that error at step k since |sin(kω)| ≤ k |sin ω|, including the
endpoint by continuity. The detector contributes another unit
of error. Individual frames have a rounding bound of 0.5001
parts per million, multiplied by at most the square root of the
number of homes in an orthonormal projection. There is a separate
numerical allowance. No sampling error from a population of
signals is asserted.

### When the same link carries current

Write z_ij,t for the determinant transporting from j to i during
the step that ends with reading t. Let f_ij,t be the outgoing
comparison from i on that same step, measured at transmission.
This is before the next return. The moving power is Q_i = ||y_i||².
The central ledger receives the additional gain

    j_i←j,t = (|f_ji,t|² − |f_ij,t|²)/5.

A static opposite power remains at the emitter. This assignment
makes the additional initial charge zero. The change in Q is the
sum of these gains exactly, since C preserves the norm and the
internal pair never leaves. Holding the inputs fixed, rotate the
phase going from lower to upper by a small positive ε and its
reverse by −ε. The real part of i times the inner product of
the output with its derivative equals the lower gain, with the
factor 1/5 in the norm. This identifies the measured current
with the phase response in the chosen normalization.

After the mesh drift the product of the three incoming phase
ratios equals

    exp(−i H (n_i,t − n_i,0 + Q_i,t − Q_i,0)).

Here H = 1/3 and n is the ternary load. The lower home receives
the conjugate of the forward phase. The oriented divergence of
the two incident loop forces cancels in the central trace. The
mute control omits the power difference. This check is circular
in the sense of an angle modulo 2π. The noisy closing meter is
an independent linear reading.

The wave equation now has an observable correction. Replacing
S_t by S_{t+1} changes the return term by

    r_i,t = Σ_j (z_ij,t+1 conj(z_ij,t) − 1) f_ij,t / 5
    x_{t+1} = 2D_{t+1} x_t − x_{t−1} − r_t.

Here D has the same local diagonal as before. Its outer part
transports each neighbouring x by z before adding. This correction
uses the actual outgoing comparisons. It vanishes on static links.
Every change of local phase common to all channels at a home and
constant over its history multiplies that home's equation by the
same unit number. The coefficient is invariant. A varying phase
reference needs another temporal comparison.

Power at the next close can be forecast separately. Replace
the future outgoing values by 2x_i,t − z_ij,t f_ji,t. At fixed
incoming powers, independent phase randomization before C gives
a mean outgoing power of (5 P_j + 4 Q_i)/25 on port j where
P_j is the incoming power on that port. This follows by squaring
the row of C and dropping the cross terms. It tests a conditional
mean, with no bound on a single draw from a stochastic model.

## 2b · Emergent consensus universe

For a fixed spatial mode measure the splitting of the two
additional returns at θ ± 1/64. Compare it with the splitting
of the constant mode. If squared angular frequencies had a
common additive spatial contribution, the ratio of the two
splittings would equal the sum of the two rest frequencies
divided by the sum of the two mode frequencies. This follows
by subtraction without a derivative approximation.
The actual law instead preserves the difference of the two
cosines. For an infinitesimal split at nonzero θ the clock
ratio would be sin(ω₀)/sin(ω). For every 0 < ω₀ < ω < π it
exceeds ω₀/ω since sin(x)/x strictly decreases there.
The two finite comparisons cannot both hold exactly at nonzero
splitting on a nonconstant mode. Indeed the derivative of
arccos(u)² with respect to u is −2ω/sin ω. Its magnitude
strictly increases as u decreases. Shifting both u values down
by (3−λ)/5 strictly enlarges their squared frequency difference.

The free relation concerns spectral labels on a network. An
eigenmode can stand still. It gives no independent measurement
of a moving body's speed. With active links even the constant
pattern usually ceases to be an eigenmode. The local coefficient
then remains measurable, while the free dispersion need not
survive. A measured local coefficient alone cannot establish
a dressed gap. No universal proper clock, three dimensional
motion, quantization of wave power, field work balance,
physical spin, exchange phase or electron identification follows.
