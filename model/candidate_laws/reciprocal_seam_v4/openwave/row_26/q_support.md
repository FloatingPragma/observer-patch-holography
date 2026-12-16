# Testing the two pair signs from Q on all six inputs

**2a.** Two ordinary stopping choices bound the weight outside the span of
AD−BC and AC+BD at the second material record. Even three ordinary
histograms need not determine that weight. Two controlled phase choices
recover it exactly.

[Replay](q_support.py) · [Rates](q_support.json) · [Tests](test_q_support.py)

Use the [Q apparatus](q_release.md) with DE compensation, fixed exterior and
sharp handoff on fresh simulated Level 202 r3000 copies (release
`20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`).
Allow arbitrary preparations at count two on the six electric words
AD, AC, BD, BC, AB, CD. The original two-arm launch has no AB or CD at
two. The additional preparations test this restriction. Use the ordinary
BC visit at three and simultaneous AB, CD at four. On separate copies
closed at two, three or four, Q reads 1597177412→1597177456 on its
**first** free field write. These words give (0,2,−2,0,4,−4)/9 exactly.
Absolute error below 1/9 resolves the five bins with calibrated zero.
Each histogram includes every attempt. There is no intermediate read.

## Ordinary bound and indistinguishable alternatives

Write the six amplitudes as a,b,c,d,e,f, allowing vectors by purification.
Let p and λ be the count-two rates of absolute 2/9 and 4/9. They equal
‖b‖²+‖c‖² and ‖e‖²+‖f‖². The undesired weight is λ+D₋+D₀ where

    D₋ = ‖a+d‖²/2,     D₀ = ‖b−c‖²/2.

Divide out the AD phase at BC. The BC word has that same phase.
The new AC, BD components are B=u b+k e, C=v c+ℓ f from the two
symmetric exchange blocks. The next two resonant outer turns each act
as (I+iS)/√2 up to phase on the first four words. Thus the count-four
absolute 2/9 rate is A=D₋+‖B−C‖²/2, by adding the two output squares.
Set r=|u+v|/2, d₀=|u−v|/2 and z²=(|k|²+|ℓ|²)/2. Then

    λ+D₋+D₀ ≤ min(1, λ + [(√A+d₀√p+z√λ)/r]²).

Indeed the direct sum (a+d,B−C)/√2 has norm √A. Replacing B−C by
(u+v)(b−c)/2 costs at most d₀√p+z√λ by Cauchy–Schwarz, and the
remaining norm is at least r√(D₋+D₀). The bound increases with each
rate. On (AC+BD)/√2 it gives .000409 or less, still below .00865
with .001 absolute uncertainty on each grouped rate at fixed gates.
The square root of the bound also limits the change of any later
event probability under normalized projection onto this span, by
projecting the purification when the bound is below one.

* Reverse only the AB, CD signs after BC on this plus input and pull
  back by the inverse BC turn to specify a second input. Counts three
  and four agree in every bin since the last visit cannot mix those
  words. The retained weight is (|u|²+|v|²−1)², below .000006.
  Count two catches λ above .99999.
* Instead specify a=d=0 and B=C=1/2 after BC. Take the new AB, CD
  amplitudes to be i u* k/(2|uk|) and ±i v* ℓ/(2|vℓ|). Pull back
  through BC. The quadratures make all four populated input moduli
  equal to 1/2 for **both** signs. At two and three the four nonzero
  bins each have probability 1/4. At four the zero bin has probability
  1/2 and both outer bins 1/4. Yet the undesired weights are .500061
  and .754432.

## A phase control on the same visits

Supply [electric phase controls](q_action.md) just before BC. Average
uniformly over exp(−ijπ E_BC/6), j=0,1,2. This removes cross terms
between the three BC fluxes 1,−3,5, preserving coherence within the
first four words. Also apply exp(−is(E_AB+E_CD)). The electric sums
are −4,+4 on AC,BD and zero on AD,BC. With θ=arg(u v*) and γ=|uv|,
use s=−θ/8 or (π−θ)/8. For the two count-four histograms form

    F± = [1−Pr(0)+A−(1−γ)p−λ]/2
    F+ = D₋+γD₀,       F− = D₋+γ(p−D₀).

Indeed the final outer-bin mass is p+λ−‖B‖²−‖C‖². Substitution
leaves D₋+γp/2 minus the real AC–BD cross term, whose coefficient
after averaging is u v* exp(8is)=±γ. Hence the sum and difference
recover both defects for every six-word input. With grouped rate
errors at most ε the errors in D₋ and D₀ are at most 2ε and
(1/γ+1/2)ε respectively, assuming matched copies and exact controls.
The tests check the linear identities on a basis of 36 Hermitian inputs.

**2a to 2b.** This tests the pair signs that enter a shared-record
interpretation. It does not establish purity within the span, a shared
physical area or an entropy-to-area calibration. Reproduce from the
repository root with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_support`.
