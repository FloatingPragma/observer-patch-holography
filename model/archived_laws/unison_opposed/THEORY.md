# Can a live field leave a measurable wave gap?

A calculation for the opposed triplets candidate with Spindle and Loom
controls. The final law remains open. No mass in physical units is input
or established. The comparison and extra recording apparatus are design
choices. Symbols name complex port readings in local frames, with
transmitted phase standards and the supplied adjacent echo service.

## 1 · Substrate

A right entrance u at the near end meets a left entrance v at the
far end. The two outputs in reverse home order are

    x = n z u − i b v
    y = n conjugate(z) v − i b u.

The two real coefficients n and b are the real and negative imaginary
parts of the native relative turn. Reflection C on the three local ports
in the common line comes before transmission for right inputs and after
transmission for left ones. Each crossing is unitary. Its rightward
charge transfer is (|x|² − |v|²)/3, the same as (|u|² − |y|²)/3.
Include both directions. The added current changes the electric kick,
retaining Gauss balance against the fixed opening charge. This balances
charge. It is not a proof of energy conservation.

Let A be the unitary that would move the right input across the mesh
with no reflection into the other triplet. The actual choice is A = SC,
where S is the live phase exchange. Given n,b both nonzero, replacing
A† below by another unitary B makes the off-diagonal block of UU†
equal to i n b (A − B†). Thus B = A† is necessary and sufficient in
this class. Zero mixing alone does not force the choice. This gives
the local rule

    U = [ n A       −i b I ]
        [ −i b I    n A†   ].

In particular it need not route a given direction around one corner.

## 2a · Observer measurements and effective quantum fields

### Three independent calculations of the same coefficient

They use overlapping records. Independence concerns the derivations.

* One adjacent exchange gives −Im(conjugate(v) x + conjugate(u) y)
  equal to b times the incoming squared norm. The real transmission
  contribution drops out for **any** link phase. A resolved pair
  calibrates b without division by a possible small phase difference.
* Form a temporal difference D = i(ψ_next − ψ_previous)/2 at a central
  reading ψ = (R,L). Write A for the next transfer and B for the
  previous transfer in this paragraph. Unitarity gives ψ_previous
  by applying the adjoint of the previous step, even when the
  links themselves respond to the wave. Set P = i(A − B†)/2.
  Let X exchange the two triplets and Wψ = (P R, −P† L). Then

      D = b Xψ + n Wψ.

  This is the finite difference between two actual readings, with
  neither time-dependent corrections nor a static-link assumption.
  XW is anti-Hermitian. Write N for ‖ψ‖², T for ‖D‖², Q for ‖Wψ‖²
  and F for Re〈Xψ,D〉. On a complete set of homes,

      T − Q = b² (N − Q),       F = b N.

  The first equation needs only norms after the differences are
  formed. T takes three local readings and no phase on the links.
  Q uses the central reading and two adjacent sets of link comparisons.
  The denominator can vanish. No estimate follows from the first
  equation at such a point. The proof holds for arbitrary unitaries
  on successive transfers, including noncommuting ones.
* At a single home the cross term can remain. Restrict the norms
  to all six components at each selected home. The same vector
  equation yields a quadratic by taking the norm after subtracting
  b Xψ. For complete local pairs this is

      (N + Q) b² − 2 F b + T − Q = 0.

  Keep both roots where consistent. The two neighboring link readings
  and the adjacent triplets suffice for the test at home 0. No closing
  survey of the rest of the sphere enters this calculation. Imposing
  the global equation pointwise would throw away the boundary term.

### Resolution and controls

For rounding error Z = √2 × 0.5001 × 10⁻⁶ in a complex port, a measured
vector with K such entries has norm error at most Z√K. A scalar
rotation or exchange matrix using measured unit phases differs from
the exact unitary in operator norm by at most Z. For the directional
difference use Z√K + Z times the measured input norm, with K = 6H for
H homes. For the local test use 18 entries at the three neighbors and
their corresponding norm. For D and the central local pair use six.
An error e in norm at measured length s costs e(2s+e) in the squared
norm. Intersect the resulting inequalities on [−1,1]. For one port
pair the error in each input or output vector is at most 2Z since
one entry uses C and the other is read directly. The signed pair
comparison uses this error on both arguments. All estimates require
the declared local phase standards. A home-dependent change of phase
constant in time cancels if transport is transformed with the ports.
Independent changing standards would need measured temporal links.

The contiguous comparisons overlap. Their counts give coverage,
not a confidence multiplier. The first resolved pair is followed by
a check of the power prediction on triples strictly after the pair.
The old electric meter gives a separate test of the resulting current.
Its reported uncertainty comes from the additive read noise.

## 2b · Emergent consensus universe

### Which clocks can distinguish the ordinary and moving modes?

For a static transfer take A with eigenphase −k. Within its two copies
the determinant of U is one and cos ω = n cos k. Put b = sin θ
and n = cos θ. Two actual settings add opposite local rotations
exp(∓i η X) after each step. Two others alter θ by ±η. The respective
half-traces are

    cos ω_± = n cos k cos η ∓ b sin η,
    cos ω'_± = n cos k cos η ∓ b cos k sin η.

The difference in either pair divided by 2 sin η sin ω gives the rate
of the positive frequency branch under that perturbation. Thus the
local exchange clock responds at C = b/sin ω and the changed hand at
C' = b cos k/sin ω. At k = 0 both rates are one on Spindle. Agreement
at rest does not give agreement in motion. At sin ω = 0 the division
is unavailable. A chosen clock gives the exact comparison

    C² + (dω/dk)² = 1,         dω/dk = n sin k / sin ω.

Here k is a transfer phase. These statements concern the principal
branch in [0,π]. A physical wavelength needs its own calibration.

For the free service let J repeat a home value on its three ports.
Then (A+A†)J/2 = J times the measured adjacency divided by three.
This follows by expanding C = 2J average − I. The same relation for
the mean is its adjoint. Every predicted half-trace above therefore
gives the centered recurrence for the reported triplet means. Use
an eigenspace once, including all its copies. The powers with the
clock probes removed give a further check. For a common right launch
of projected size w and a silent left launch, the projected left
amplitude at tick t is −i b sin(tω)/sin ω times the opening vector.
Consequently

    ‖L(t+1)‖² + ‖L(t)‖² − 2 cos ω Re〈L(t),L(t+1)〉 = w² b².

Dividing by w² sin²ω measures C² on this launch. It does not require
reading either clock probe or knowing the opening phase of a cycle.

### Which frequency survives the transfer?

On an unwrapped spectral branch, the centered dispersion is exactly

    sin²ω = b² + n² sin²k.

For the Spindle turn the centered frequency sin ω at k = 0 is
b = 1/2. Twice differentiating the half-trace gives the inverse
curvature b/n = 1/√3 of the angular branch there. The rest angular
frequency is θ = π/6. These are three different comparisons.
Neither the finite graph nor the readings calibrate a translation
generator in meters, a physical energy unit or a continuum limit.

A single localized release supplies a useful countercheck. On a
unique shortest path of length r a first response must travel every
time. The common opening is invariant under the first C. Each
subsequent change of port multiplies the amplitude by 2/3.
Taking the squared norm gives n^(2r) (4/9)^(r−1) / 3. This includes
arbitrary evolving link phases since there is just one leading
path. Earlier readings vanish. A resolved front thus travels one
adjacent span per echo tick, even though |dω/dk| ≤ n < 1 on Spindle.
A front and a packet's group motion are different measurements.
Agreement of the selected two clock probes at rest cannot settle
which effective metric, if any, describes a moving localized body.
No stable particle identity, spin, exchange or absolute mass follows.
