# From signed returns to a test of coherent transmission

[Detector results](README.md) · [Circuit histories](instrument.py) ·
[Survey and acquisition](measure.py) · [Certified arithmetic](certificate.py)

## Instruments and assumptions

Use the [c2–c6 construction](../../../../SPEC.md#declared-construction),
the [same oscillator calibration](../../../row_04/quantum_flight/PROOF.md)
and [dressed full exchanges](../../../../electric.py). The positive modes
of the complete chart turn by the diagonal matrix R with entries
exp(−iφ), where cos φ = 1−h²k/2, h = 1/3, κ = 18. For each exchange
the outgoing seam change J comes from the actual charge difference. In
the radiative coordinates it translates by α(J) before the turn. The
replay checks the final electric difference against the real recurrence.

The short trip books a swap then the reverse. The winding walks all six
edges then reverses the four interior swaps as in the earlier [charged
circuit](../../../../observer_tests/photon/charge_loop_quantum/README.md).
Six idle records precede each winding swap. In both programs the full
stock word returns. The stationary references balance the initial charge.
Their gradient is orthogonal to the radiative modes. The numerical
program evolves only changes on the operated circuit. Each route starts
and ends in the same charge sector. A separate calibration of that route
against idle on the same blank fixes its overall phase to positive
vacuum overlap. This removes the scalar longitudinal and internal route
action. The controller, erasure of the path records, phase calibration,
clock alignment and padding of the shorter arms are supplied assumptions.
All arms of every receiver test have a common initial and final count.

Write dₐ for a complete sender circuit displacement on vacuum and L for
its duration. The first displacement at release is xₐ = Rᴸdₐ. For input
basis a the emitted history including the unread controller r is

    |ψₐ⟩ = Σᵣ (−1)^(ar) |r⟩ D(dᵣ)|xₐ⟩ / √2 .

Here D(d)|x⟩ = exp(i Im x†d)|x+d⟩. A single controlled write followed
by discarding the orthogonal control kills every off-diagonal term in
its controlling basis. The same holds if the first choice is copied
irreversibly. More generally a single controlled unitary, with the
control then ignored, is a measurement and preparation in its own
basis, even with control-only rotations before and after. Two such
writes therefore attain the minimum in this class. The earlier
[unread location result](../PROOF.md) is unchanged.

For a receiver displacement b after its L comparisons and a start at
wait w, the effective detector at release is V = D(β), β = R^(−w−L)b.
This removes only a common rotation of the output. No inverse flight
occurs. An interference test of i and j on input v returns

    zᵢⱼ(v) = ⟨ψ(v)|Vᵢ†Vⱼ|ψ(v)⟩,     ψ(v) = Σₐ vₐψₐ .

Real and imaginary parts are the means of two signs. The replay sums
both r outcomes before taking either mean. The sign changes are
calculated from displaced coherent overlaps, including the Weyl phase.
No sender result or comparison with a retained pointer enters a sign.

## The short timing comparison

Let H = C A⁻¹ Cᵀ with C the oriented boundary columns and A the face
areas. Let P and Q be the first outgoing impulses on 44–48 and 4–8,
respectively +3 and −1 in ascending orientation. Both return impulses
have opposite sign. Now d₀ = R(R−1)α(P), d₁ = 0 and
β = R^(−w)(1−R⁻¹)α(Q). In an orthonormal positive seam mode of
eigenvalue k, α(P)* α(Q) = PₖQₖ / (2κν), ν = sin φ / h.
Multiplying the two differences gives

    θ(w) = 2 Im d₀†β = (h³/κ) Pᵀ H U_{w+1}(I−h²H/2) Q ,

where Uₘ(cos φ) = sin((m+1)φ)/sin φ. The independent [integer and
rational calculation](test_receiver.py) gives PᵀHʲQ for j = 1,2,3 as
0, 0, 108/319. Thus θ(0) = 0 and θ(1) = 2/232551. This is the phase
contribution of the second action. In every off-diagonal input term of
the idle versus probe fringe the two r values give the factor
(exp(iθ)−1)/2. The immediate probe is therefore exactly blind to the
input phase. The remaining factors from the first action and probe
determine the observed nonzero contrast one wait later. A null in this
test concerns this detector and these starts only.

## A sign which a classical replacement cannot reproduce

Let E be the channel from the calibrated input to everything available
to the receiver. For input indices a,b and appointments i,j define

    G[ai,bj] = Tr[E(|a⟩⟨b|) Vᵢ†Vⱼ].

Transposing just the input indices gives the Gram matrix of Vᵢ|ψₐ⟩.
For each pair i,j the two diagonal input entries of G are the Z+ and
Z− signs as complex means. Let ΔX and ΔY be the differences across
the two input phases (1,±1)/√2 and (1,±i)/√2. The other two entries are
(ΔX+iΔY)/2 and (ΔX−iΔY)/2 in that order. Same-appointment blocks are
the identity. Thus six prepared inputs supply the reference comparison
by linearity. No physical entangled reference is required.

Suppose the apparatus measures the input with positive effects Mₛ
and prepares σₛ from that classical answer. G is then the sum over s
of Mₛ transposed, tensored with the matrix Tr(σₛ Vᵢ†Vⱼ).
Both factors are positive semidefinite. Factoring each into Gram
vectors gives the hypothesis of [productGram](Receiver.lean), which
proves every quadratic score nonnegative. An integral of such terms
obeys the same inequality. This excludes a classical answer as the
sole resource for preparing the receiver system. It assumes the same
quantum control of each appointment in every pair, free choice of the
probe, no other input channel, and reliable calibrated input phases.

With only two appointments the Gram matrix in appointment order has
identity diagonal blocks and a contraction T off the diagonal. The
partial transpose simply replaces T by its transpose, of equal
operator norm. That matrix is still positive. Three choices are the
minimum for this witness. A positive score alone cannot establish
that transmission is classical.

## What is certified

Each `idle_plus_two` or `idle_plus_three` in [the record](banks.json)
gives the selected wait, calculated lowest eigenvalue and number of
negative appointments among 127 or 126 schedules, respectively.
The settings are exploratory. The leader in the four-choice
calculation fixes the appointments and the vector before drawing
counts. The vector stores pairs of integer components. For each
appointment pair, `positive` gives its indices and the positive counts
in input order Z+, Z−, X+, X−, Y+, Y−, two quadratures per row.
There are N = 2³⁶ independent simulated copies per sign on full loops
and 2⁴⁶ on short trips. These are aggregate binomial draws. The
`controls` and `start` entries instead give calculated means with
neither sampling nor rounding uncertainty intervals.

For the stored vector normalized to length one write wᵢ for its two
components at appointment i. The real linear map from the six complex
signs to the four complex entries for i,j has operator norm one in
Euclidean norm. Thus in the quadratic score the squared sum of real
sign coefficients is bounded by

    Σ_{i<j} 4 ‖wᵢ‖² ‖wⱼ‖² ≤ 2.

For independent ±1 means Hoeffding bounds an absolute error a by
2 exp(−N a²/4). At a = 6.5/√N, the union bound across all
95 scores is 190 exp(−6.5²/4) < 0.005. Rounding each simulated
probability to twelve places adds at most √144 × 10⁻¹² by
Cauchy–Schwarz. The [integer replay](certificate.py) uses the looser
total allowance 7/√N. No floating-point eigensolver enters that
decision on the count record. Simulation and calibration error are
separate. The [test](test_receiver.py) rebuilds the chart from the
archive, uses a seam eigensystem and normal-ordered displacement
elements, and compares all signed counts and selected four-choice
eigenvalues. This is a second numerical calculation under the same
quantization assumptions.
