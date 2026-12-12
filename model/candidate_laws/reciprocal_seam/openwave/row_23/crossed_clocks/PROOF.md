# From the coincidence table to both phase responses

## The three settings

Use the [strict-column reduction](../released_onset/PROOF.md) and
[local c1 comparison](../pair_response/measure.py). With the minus sign
absorbed into the moved basis vector, the unchanged and moved labels
carry equal amplitude for either private coin. A full swap exchanges
the labels and supplies the corresponding shift of three electric thirds.
It introduces one common minus in that basis. Restoring the initial
labelling at the end gives even swap parity. No charge moves during
free evolution of a branch.

The two location outcomes have signs + and −, giving Z. At phase 1
give the blank sign + and either surviving outcome sign −, giving X.
At phase i give the blank sign − and either surviving outcome sign +,
giving Y. This follows by expanding the blank amplitude
(a₀ + u a₁)/√2 at u = 1 and i. The sum over all outcomes gives I.
[Acquisition](acquire.py) keeps all nine joint setting pairs in
location, phase 1, phase i order. Each table is packed in row order,
with location 0,1 or blank,0,1 on its two axes. Counts are calculated
probabilities multiplied by 10¹² and rounded. The two arms keep
coherence or copy A's initial location to a private tape.

The [reader](read.py) expands the two-qubit operator as
Σ Cᵢⱼ σᵢ ⊗ σⱼ / 4, where C are signed coincidences for I,Z,X,Y.
For a fixed terminal A word a the B fringe is

    z_B(a) = 4 ρ[(a,1),(a,0)] .

Equivalently, take the conditional X and Y averages and add i times
the second to the first. Each a has probability 1/2. Take
−arg(z_B(1)/z_B(0)) for the phase of A acting on B. The reverse
phase uses the corresponding A fringes. Thus each directional
measurement alone could be reproduced by a sharp controller. The
comparisons where both choose phase settings separately check the
coherent implementation.

## Why stationary delays suffice on the uncontacted chart

Let x(t) and y(t) be the two signs at record t = 0,…,31. The difference
of the two A word histories in units of one move is exactly x(t).
The difference of their electric launches in the same unit is
x(t)−x(t−1), taking x(−1)=0. At B the difference in the two locations
during the same step is y(t). Let E_BA(k) be the electric increment on
B from one positive launch at A after k field steps, with E_BA(−1)=0.

One can see the direction of propagation explicitly in the
[one-step displacement](../pair_response/measure.py). For each
transverse line write R = exp(−iφ), v_t = (R−1) α d_t, where d_t
is the vector of the three actual binary labels during that
interval. The line's displacement amplitudes α have a common
complex phase, so G = α†α is a real matrix. Let F(1) be the
[one-step quadratic phase matrix](../released_onset/PROOF.md)
including the static part. Composition in chronological order
gives a final displacement D = Σ R^(31−t) v_t and a phase

    −Σ_t d_tᵀ F(1) d_t
    + Σ_{r<t} Im[(R^(t−r) v_r)* v_t],

with the second term summed over lines. This follows inductively
by rotating the old displacement, then adding v_t with its Weyl
phase. A dressed swap permutes the labels, so there are no
additional branch-dependent factors at a switch. The inner product
for the receiver's two paths adds Im(D₀* D₁). The modulus depends
only on D₁−D₀ and thus only on the receiver's switches.

Take the phase difference between the two sender words. For r<t
the composition term contributes a cross term proportional to

    |R−1|² G_BA sin((t−r)φ) [x(r)y(t) + y(r)x(t)].

The final inner product contributes the same coefficient times
x(r)y(t) − y(r)x(t). The later sender term cancels. With the
reader's negative-argument convention the net coefficient is
−2 |R−1|² G_BA sin((t−r)φ), summed over lines. At lag zero it is
2 F(1)_BA. This proves a stationary causal bilinear phase for
these signs, including the correlated noise on the two probes.
To identify each coefficient with the separately measured step
response, specialize to x=y=1 for n successive intervals. The sum
Σ_{k<n}(n−k)g_BA(k) is exactly the [single-launch phase](../released_kernel/PROOF.md)
(3h/κ) Σ_{k<n} E_BA(k). First differences identify the cumulative
coefficients and a second difference gives each lag below.

The third word m is unchanged until trace-out. For each m the
fringe thus has the same multiplier under a change of A location.
Summing the two terms before dividing preserves that multiplier
whenever the resulting fringe is visible. Dephasing and local
rotations can change the initial fringe without changing this ratio.
The explanation assumes independent initial words on the same
pre-birth field. An intervening echo of the third pair recombines
its different incoming histories and invalidates that cancellation.

Collecting the phase contributions and changing the summation index
gives the retarded convolution

    φ_BA = Σ_t y(t) Σ_{u≤t} g_BA(t−u) x(u)     modulo 2π
    g_BA(k) = (3h/κ) [E_BA(k) − E_BA(k−1)].

Reverse A and B for φ_AB. The [single isolated phase](../pair_response/readings.json)
θ = 9h/(2κ) is measured once at 1, so 3h/κ = 2θ/3. The
[step responses](../released_kernel/records.json) were computed by
real seam and face propagation. The new joint readings instead
advance the complex displacements and overlap phases separately
for all eight words. The transfer coefficients are inferred
**before** the comparison to the step responses.

## Inverting the two clocks

Fix y(t) = (−1)ᵗ. Use the 32 rows of the Sylvester matrix H as x.
For each direction multiply the phase column on the left by Hᵀ/32.
The resulting vector a for A acting on B has

    a(u) = Σ_{k=0}^{31−u} (−1)^(u+k) g_BA(k).
    a(u) + a(u+1) = −g_BA(31−u)         with a(32)=0.

For the other direction the corresponding vector b has

    b(t) = Σ_{k=0}^t (−1)^(t−k) g_AB(k).
    b(t) + b(t−1) = g_AB(t)             with b(−1)=0.

The reader constructs the two forward matrices from unit lags and
checks both inverse products after clearing the denominator 32, using
integer arithmetic. [Lean recover](Interaction.lean) proves what
these identities imply for a real linear phase observation. This is
minimal in the class with one real phase per direction and setting
and 32 unrestricted real causal lags per direction. Fewer than 32
settings leave a null space. No reciprocity constraint is used.

A phase reader alone leaves integer aliases. On the calibrated
construction Σ (32−k)|g(k)| ≤ 1.545 in each direction using the
pulse readings. This bounds every signed programme strictly below
π. We infer uniqueness only in the no-wrap class. For example, an
alternative g with 2π added at any one lag is indistinguishable by
these angles. A response outside the first 32 lags, a nonlinear
interaction invisible at the selected amplitudes, and a simultaneous
rescaling of the action and phase standard are also not measured by
this test. Within the stated linear class a bound ε per recovered
coefficient implies a bound 32ε on the difference in their finite
Fourier sums at **any** frequency. There is no division by a shallow
or zero optical response.

## Three correlations exclude all separated mixtures on this reader

On the tested sector the local X,Y,Z means have squared norm at most
one. A product of such responses, with vectors (x,y,z) and (u,v,w),
satisfies

    2(1 + zv − xu + yw)
      = (1−x²−y²−z²) + (1−u²−v²−w²)
        + (x−u)² + (y+w)² + (z+v)² ≥ 0.

Positive mixtures preserve the inequality
([Lean separated](Interaction.lean)). At 1 and 10 with both signs
alternating, the measured ZY, XX, YZ numerators are −18593027041,
992977180647, −18634853221 in 10¹² divisions. The sum 1 + ZY − XX + YZ
is negative by 30205060909 divisions. There are 21 probabilities in
these three tables. Even one division of error per probability
cannot reverse the sign. This is an entanglement witness conditional
on the calibrated operators and independent local settings. A
classical controller given both settings need not obey the bound.
The witness was chosen from the negative partial transpose seen on
this comparison. The corresponding eigenvalue minimum over all 108
settings is −0.007598603, and only one is below −10⁻⁶. With A's
location on tape the minimum is +0.001138482.

## Actual intervention and numerical scope

[The additional acquisition](contact.py) inserts c1 after record 16
at M, the third pair. For each final label j, sum the coherences
of incoming labels m,n with weights J[j,m] J[j,n] on the two strict
columns. Blank and unchanged have zero subsequent displacement, and
moved has one. Trace over all j. The private M mark keeps m=n only.
For each original label the three outgoing probabilities then do
not depend on A or B. The extra random third histories again carry
a common phase multiplier between the two A choices. We compare
the phases on both arms, allowing the two moduli to differ. Each
setting in contact.json holds two banks of four location versus
phase tables in the order ZX, Z at phase i, XZ, phase i at Z.

For a conservative one-division error in a joint probability,
either directional conditional fringe coordinate has error at most
6 × 10⁻¹² from the signed sum and factor two. Visibility exceeds
0.251 on the main arm. The chord bound on each argument therefore
gives phase difference error below 7 × 10⁻¹¹ radians. Walsh averaging
and the adjacent sum cost at most a factor two, giving 1.4 × 10⁻¹⁰
per recovered lag. A held sign programme costs at most a further
528. In the contact arm the check enforces visibility above 0.001,
which conservatively gives less than 0.000019 radians propagated
error on a held comparison, smaller than the observed miss. These
are counter quantization bounds on computed expectations. The
smaller maximum numerical residuals in comparison.json do not
claim this sensitivity for finite shots or bound all errors in the
shared physical assumptions.
