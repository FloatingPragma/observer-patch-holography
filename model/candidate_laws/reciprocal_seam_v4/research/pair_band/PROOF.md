# From two occupied sites to a retention bound

Use the actual alternating bond matrices on the [funded path](README.md). This proof projects onto an explicit invariant family. It makes no assumption that those modes exhaust the dynamics. The calculation is related to the travelling bound states of [periodic XXZ circuits](https://arxiv.org/abs/2107.05715). Here the local comparisons and amplitudes can be checked [directly](../strings/README.md).

## A two-dimensional part of each cell angle

Write z = it, B = z+1, C = z+1−i, D = |B|²+|C|². For ordered sites x<y let x=2j+p and y−x−1=2k+h with p,h in {0,1}. Put

    Z = (B−2)(C−2)/(BC),            r = z(z−i)/(BC),
    Rₜ(x,y) = Zʲ [(C−2)/C]ᵖ rᵏ × [z/C if p=0 else (z−i)/B]ʰ.

The amplitude is Rₜ/√D up to a common phase, normalized on x=0,1 and every y>x. This is the [two-tag specialization](../strings/README.md#finite-relative-norm). The substitution also gives the well-defined limiting cases t=0 and 1.

The even layer maps each mode to the same mode translated right one site with factor (z−1)/(z+1). After the odd layer it has acquired a phase. In a fiber at fixed K=arg Z, the even layer followed by a one-site left shift is unitary. Its displayed eigenvalues distinguish the two real parameters t at a generic K. Hence the two profiles are orthogonal even where a period phase alone would fail to distinguish them. Indeed K decreases with derivative −2D/|BC|², of integral −4π on the real line, so this counts both branches once up to zero-measure endpoints. The selected subspace reduces the period. Its complement evolves unitarily too.

## Exact integral for a finite launch

For finite amplitudes c at nonnegative x,y let N=Σ|c|². Fourier transforming the leftmost cell gives the total weight of this projection as p₀=e₀, where

    eₘ = ∫ |Σ conjugate(cₓᵧ) Rₜ(x,y)|² |r|²ᵐ dt / (π |BC|² N).

The integral runs over real t. The open-ended sum over the gaps beyond the probe is already included. In fact, increasing y by 2m multiplies a mode by rᵐ, preserving both parities. Summing the tails with y−x>2m thus gives eₘ. Cross terms of the two profiles vanish in this restricted sum too. Translation of both sites preserves all gaps. Consequently eₘ holds after every layer for the projected contribution. No assertion of conserved total near probability is needed.

[projection.py](projection.py) clears the common denominator of the sum over the launch. On the imaginary z axis the conjugate of a polynomial is obtained by conjugating its coefficients and replacing z by −z. Close to the left, where the poles are −1 and −1+i. The integral is twice the sum of those residues divided by N. The integrand decays at least as |z|⁻⁴. The code works with Gaussian integers and exact rational coefficients. [Tests](test_pair.py) integrate the normalized relative amplitudes independently and check both sides of a rational threshold.

## Turn projection into an observable

Call u the normalized evolved projected part and let H keep y−x≤2m. The norm of Hu is √(1−eₘ/p₀). Testing the whole vector against Hu/‖Hu‖ gives a contribution √(p₀−eₘ) from the projected part. The normalized tester has perpendicular component of length √(eₘ/p₀) relative to u. Its overlap with the remaining part of the launch therefore has magnitude at most √(eₘ(1−p₀)/p₀). The probability in range is at least

    max(0, √(p₀−eₘ) − √(eₘ(1−p₀)/p₀))².

This allows worst-case destructive interference. For the sharp opening p₀=2/5. The seven visits yield 13/20 and a lower probability above .5091 within eight. The eight-site pulse gives 15286/15625 and a probability above .96228 within four. The moving launch gives p₀=.987046… and a lower probability above .95479 within six. These statements concern one terminal record per copy. A succession of projective location measurements on one copy changes the experiment.
