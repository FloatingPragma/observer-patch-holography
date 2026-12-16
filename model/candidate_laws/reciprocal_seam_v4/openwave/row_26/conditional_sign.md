# How much of a hidden sign can the receiver recover?

**The launcher's uncertainty given the unmeasured quantum region falls by exactly the regional entropy increase. No classical answer on one release achieves its slope on these pulses.** Both calculations use the same fair sign. The exact cancellation is a conditional entropy identity. It supplies no independent boundary survey.

[Signed guides](mark_limit.md) · [Regional algebra](current_ball.md) · [Calculation](conditional_sign.py) · [Predictions](conditional_sign.json) · [Checks](test_conditional_sign.py)

## 2a · A sign hidden until comparison

On each [compact pulse](compact_current.md) retain the fair launch sign σ privately. C fixes the central clock interval |m−1/2| < S=1/40. D estimates the initial velocity variance on fresh copies. Only after C has reported an answer may the launcher reveal σ to compare records. Retain every trial. Use natural logs and right derivatives in the **power** t of the displacement σ√t. Both widths w use this same aperture.

In a finite family R of thermal modes let the blank occupations be nᵢ>0 and the displacements σ√t αᵢ. Each sign preserves the entropy of R. Thus the Holevo information χ equals the untagged entropy increase and

    H(σ | R) = ln 2 − χ,       χ′(0) = Σ βᵢ |αᵢ|²,       βᵢ = ln(1+1/nᵢ).

Indeed the mean modular change is t times that sum and the relative entropy of the balanced mixture is O(t²) at fixed restriction. The [increasing restriction proof](current_ball.md#two-independent-routes-to-the-derivative) gives the limiting slope Y=π²∫(S²−T²)h(T)² dT/S, T=m−1/2. D independently predicts Y from stress. This conditions **the sign on R**. Conditioning R on the sign instead gives unchanged entropy.

For a fixed finite measurement on R write pᵧ(u) for outcome probabilities at amplitude u. Nonzero effects have positive blank probability. Expanding the mutual information gives

    −H′(σ | answer) = I′ = ½ Σ pᵧ′(0)² / pᵧ(0) ≤ C = Σ 2|αᵢ|²/(1+2nᵢ) < χ′(0),

where the inner primes use u and the strict inequality needs a nonzero displacement. In the thermal number basis successive probabilities have ratio exp(−βᵢ). Differentiating the displacement gives ρ′=(ρL+Lρ)/2 with symmetric logarithmic derivative

    L = 2 Σ (αᵢ aᵢ† + αᵢ* aᵢ)/(1+2nᵢ).

Cauchy–Schwarz on each effect bounds the Fisher information by ⟨L²⟩=2C. Also 2 tanh(β/2)<β. Measuring L yields a Gaussian of variance 2C and mean 2Cu, attaining the bound. Its sign alone retains 2/π of C. Number counts carry **zero** information about σ, even when their entropy derivative predicts Y. These detectors require supplied mode and phase access.

For C's clock modes put s=2 atanh(T/S) and B(x)=∫h(T) exp(ixs)dT. The matched quadrature slope is 2∫ tanh(πx)|B(x)|² dx/x from β=2πx and displacement B(x)/√x. Use finite bands and refining bins first. Oddness at zero and rapid decay give convergence. This calculation tests one clock channel. The next bound covers any one-release detector.

## A finite comparison even with all guides

Use the product launch of [the same sign on every pair](mark_limit.md#the-actual-collective-launch), weights wⱼ summing to one and bₙ=‖BⱼΩ‖² at N sweeps per unit m. For any measurement without side information, even chosen using t, let p₊ and p₋ be its two outcome laws. Then

    I ≤ 1 − Σ √(p₊p₋) ≤ 1 − |⟨Ψ₊,Ψ₋⟩|
      = 1 − ∏ |(1−twⱼ bₙ)/(1+twⱼ bₙ)| ≤ 2t bₙ.

For posterior bias x, ln2−H₂((1+x)/2) ≤ 1−√(1−x²) by comparing derivatives on [0,1] and reflecting. Average and use Cauchy–Schwarz on the effects, then telescope the product. A supplied interference measurement in the sum and difference of the blank and the normalized amplitude derivative attains slope 2bₙ. The bound per sign also holds for independent fair signs on many launches with joint detection. Apply the information chain rule, fixing earlier signs and averaging later ones to obtain a single-sign detector. This does not bound a coded ensemble with correlated signs by the same argument, or quantum side information.

For the actual binary tap per pair take two continuing writes per sweep and the calibrated peak at 33 sweeps from pulse centre. At unit strength on a single pair let p be the two-pair agreement frequency and c the blank frequency. The sign information slope is (p−1/2)/c² by the signed tap law. Reading this tap independently on each pair gives the same summed slope since the amplitude scores are independent on the blank and Σwⱼ=1.

| Width | N | Tap | Finite bound | Field quadrature | Field Y |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1/80 | 5120 | .00002468 | .29128647 | .28182926 | 2.08599349 |
| 1/160 | 10240 | .00002468 | .29128647 | .28904278 | 4.38930334 |

The full coherent field arms have overlap exp(−2tb), with b=∫₀^∞ ω|ĝ(ω)|² dω from the [guide spectrum](mark_limit.md#a-response-action-and-its-calibration), g the compact primitive of h. Hence the global bound is 2b≈.29134297. Independently, Parseval, Cauchy–Schwarz and the Dirichlet interval inequality give b≤π‖g‖₂‖h‖₂≤2w‖h‖₂². Thus for S≥2w the fraction 2b/Y is at most **8/(3π²)**. The numbers are quadrature and preparation checks. No finite guide entropy convergence or achieved counting precision is assumed.

## 2b · A mixed blank and a shared sector

In a [fixed exact code](sector_area.md) whose logical algebra contains the driving Weyl unitaries, every shared sector projection commutes with the drive. All its probabilities, including on a mixed regional blank, are unchanged by either sign. Its fixed edge cost cannot fall. Recovering only the terminal counts would not imply this premise.

There is a finite correction on the guides. Write B=Σ√wⱼ Bⱼ. If a fixed Hermitian score Z commutes with B, the exponential launch leaves it unchanged. The actual product differs from that launch by (t/2)Σwⱼ(Bⱼ²−bₙ)Ω+O(t³ᐟ²) in vector norm. Independence on the blank gives

    |∂ₜ⟨Z⟩₀| ≤ SD₀(Z) √[Σ wⱼ² Var₀(Bⱼ²)].

For bounded blank deviation this tends to zero under N² max wⱼ→0, since ‖Bⱼ‖=O(N) and bₙ stays bounded. The bound permits growing deviations. As a control take K equal pairs with a single contact Bⱼ=Jⱼ. The six X signs give ⟨J²⟩=1, ⟨J⁴⟩=5. The average of Jⱼ² has slope 4/K, saturating the bound. This commuting score need not be a shared sector. A changing code or an independent response of proper area at fixed volume remains open.
