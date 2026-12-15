# A price from either bank

**1 · A difference of two debits cancels a fee per
stock.** This uses one sign at a time. Agreement
with the transfer frequencies is an independent
check of the same two-band description.

[Switch](WORK.md) · [Count reader](reader.py) ·
[Finite generator](bank.py) · [Tests](test_records.py)

## What is prepared?

For n = 8 or 10 set T = 2ⁿ and L₀ = 512T. Use radians
per T matched counts. A label ℓ has three integer
components from −4 to 4. At pitch j set

    k = 2π(ℓ + j ẑ)/L₀,    Fℓ = ∏ᵢ [cos(πℓᵢ/10)/√5],
    pℓ = Fℓ²,              y = c T sin k.

The product weights sum to one. Each holder calibrates
c from the [travelling neutral signal](../TRAVEL.md).
For D = 8T the ruler divides the bounded angle at
q = π/(4D) by D sin q. Use j = 32 and 128 to infer
the price. Reserve j = 64 for delivery.

In the lowest pair of parities at zero pitch, keeping
the odd spatial terms gives x τ_z + τ_x σ·y. Here τ
acts on parity, σ on the two spin labels and x is the
positive rest price. Squaring gives e² = x²+|y|².
The positive projector is (I+H/e)/2. Its diagonal
on the selected positive parity and the negative
projector's diagonal on the other parity both give

    αℓ = (1+x/e)/2,           A = Σ pℓ αℓ.

The forward probability at full turn is A². On that
branch each excitation has energy e with weight
pℓ αℓ/A. Let s = +1 for L and −1 for R. With a common
stock fee μ per count, the conditional debit is

    Wⱼˢ = s Tμ + (Σ pℓ e + x)/(2A).

The reader uses W₁₂₈ˢ−W₃₂ˢ from the same bank.
It separately inverts the two forward frequencies.
Both tests use the same ruler. They require a fixed
fee across settings and the same charged and neutral
speed. The actual replay adds Tμ = .09.

## How is the debit read?

Measure the store loss relative to its prepared
centre. On fresh copies ask binary questions with
probability (1+sin(h loss/d))/2, h = 1,3,…,19.
Use d = 4 locally and d = 8 for the sum across stores.
The input amplitude at offset u is

    ψ(u) = cos(πu/(2Λ))/√Λ     for |u| ≤ Λ

and zero elsewhere. Use Λ = 1 or 1/1024. Its symmetry
multiplies the sine signal by a real gain. Integrating
the squared amplitude against cos(hu/d) gives

    b(t) = sinc(t/π) + [sinc(t/π−1) + sinc(t/π+1)]/2,
    t = hΛ/d,       sinc(z) = sin(πz)/(πz).

The sum has gain b² since the stores start independent.
Measure each gain by the corresponding cosine question
on blanks. For a signal a ± δa and gain g ± δg require
g > δg. The error on a/g is at most
(δa+|a/g|δg)/(g−δg). The prescribed drive instead
uses a supplied phase comparison. On an energy
eigeninput, applying free evolution on opposite sides
of the switch on two coherent arms gives the same
characteristic function of the change, with unit gain.

For z = debit/d take the mean of the polynomial

    Σₖ binom(2k,k) sin(z)^(2k+1) / [4ᵏ(2k+1)],    k = 0,…,9.

Expanding the sine powers gives the ten coefficients
in [harmonics](reader.py). Multiply by d. This recovers
the mean even for a spread of debits on a single flag.
For the low branches e < .68 and |Tμ| ≤ .125. At
most two excitations occur locally and four jointly.
In a neutral disturbance the two fees cancel.
Thus |z| ≤ .34 and the omitted series in z costs
less than .35²¹/(1−.35²). Other bands carry less
than 10⁻¹⁴ weight per momentum before projection.
Even the smaller projection has weight above .02.
Each energy is below 610. The absolute coefficient
sum before multiplying by d is at most π/2 by the
sine expansion. The reader adds 2 × 10⁻⁸ per debit
for both errors, allowing all four excitations.

Use the three measured flag frequencies to weight
the three local conditional intervals on each side.
The independent total must meet their sum, including
the errors in the frequencies and products. Repeat at
the half turn and on the reserved pitch.

## What does the inversion guarantee?

For the [rest links](../../SCALE.md) with coupling
a between 3π/64 and π/16 the singular value bounds
put x in [.20,.36] at both depths. For a trial
interval enclose each positive e using both endpoints
of x and the measured speed. A increases with x and
decreases with c. Enclose numerator and denominator
separately. Split into 64 intervals and retain the
hull of all intervals that can pass. Repeat seven
times. An empty set rejects this description.
No single-root assumption enters.

The [finite checks](test_records.py) compare the
prepared profile with the low singular vector to
within 3 × 10⁻⁹. The omitted even spatial term has norm

    a T Σᵢ (1−cos kᵢ)²/2 ≤ a T Σᵢ kᵢ⁴/8.

This is below 1.1 × 10⁻⁸, and below 2 × 10⁻⁹
for delivery. Diagonalizing (dI−2S)J at each k,
with d = 1+Σᵢ(1−cos kᵢ)²/2, gives the signed rest
terms used by the simulator. The low term moves at
most by the norm above. The other weights pass the
spill check on all settings. The slope of α in the
rest term is at most 1/(2e). With A ≥ .5 these
errors fit inside 2 × 10⁻⁷ per forward rate and
per conditional forward debit, hence 4 × 10⁻⁷ on
the debit difference. These are numerical checks
on the listed arrays.

For the held forecast intersect the work and admission
intervals. Deduct the predicted kinetic and rest
contribution at 32 from that debit to bound the fee.
Add it to the prediction at 64. The exposed segment
costs nine rungs on either transfer and zero on a
neutral result. The predicted mean is
9[A²+(1−A)²] with an additional 4 × 10⁻⁶ allowance.

## Count uncertainty

The [count rule](../read.py) uses 2⁵⁰ synthetic
attempts per question. For N admitted trials the
radius is √(log(2 × 65536/.01)/(2N)) + 4 × 10⁻⁸.
For independent repeats within each question,
conditional on admissions, Hoeffding's inequality
and a union bound give at least .99 simultaneous
coverage. The three replays together fit this budget.
Shared records and paired seeds require no independence
between questions. This bound assumes the declared
apparatus and exact setting labels. It does not cover
systematic miscalibration or establish the feasibility
of accumulating that many records.
