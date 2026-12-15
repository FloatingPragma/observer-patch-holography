# A held pair and an independent change of radius

**The two angular coefficients from the triple miss the mean response of its three pairs.** Even allowing a different volume correction for each size, the angular survey fails a specific independent radius control for every common isotropic reporting error confined to a hemisphere. A deliberately randomized detector can pass if it sometimes reverses the direction.

[Readings](cap_family.json) · [Calculation](cap_family.py) · [Quadratures and interval certificate](test_cap_family.py) · [Triple comparison](angular_caps.md)

## 2a · Hold back the pair measurements

Use [the two drives on GHI](two_units.md) or their counterparts on BFA after a complete five-write sweep, with waits counted. Level 202, radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Use independent copies for different cuts. On one side take the triple, then on separate trials each of its three pairs. The other side takes the complement in the nine. Both read a covariant spin direction on the paired factors of dimension d of the [two-colour class comparison](class_screen.md). Supply aligned frames. Compare directions after recording. These are calculated follow-ups with joint instruments on each side.

For directions separated by θ, the spin singlet gives s=(1−cos θ)/2 with density d s^(d−1) on [0,1]. Keep every answer, including d=1. The proposed unit-sphere scores are

    ξ = asin √s,      a = sin²ξ,      v = (ξ − sin ξ cos ξ)/2.

The area and volume units at a common curvature radius R are 4πR² and 4πR³. Here **v=πw** in the notation of the triple comparison. The unresolved term Z is the mean ln d. The logical entropy slope is −Z′ at each uniform blank.

In order d=1,…,4 the triple symmetric, mixed and alternating laws are (1,2,3,4)/10, (1,4,3,0)/8, (1,0,0,0). The even pair contains zero, one or two symmetric doublets, giving (1,2,3,0)/6. The odd pair contains the two-doublet determinant and a doublet, giving (1,2,0,0)/3. The mean even probability over all three pairs equals X of the triple by the swap sum. Thus the binary drive changes that mean by 1/6000. The ternary drive leaves it fixed.

Per unit drive, the unblurred results are

| Cut and drive | a′ | v′ | Z′ |
|---|---:|---:|---:|
| Triple binary | .144444 | .102265 | .693147 |
| Triple ternary | .279630 | .154080 | 1.098612 |
| Mean pair binary | .069444 | .047042 | .318257 |

The triple equations Z′=αa′+βᵥv′ give α=.87533124 and βᵥ=5.54156660. The pair prediction exceeds its value by .00321661 per unit, or **5.36 × 10⁻⁷ nats** on the actual drive. Additive offsets cancel. A free volume coefficient for the pair alone could absorb this error.

## 2b · An independent volume control

Test the specific interpretation as an **average of geodesic balls**. For a fixed cut displace every sampled rim by the same infinitesimal proper distance Rδ, leaving the class register and entropy unchanged. This correction assumes an entropy-neutral collar. At either endpoint clipping ξ+δ to [0,π/2] has zero first-order effect because the endpoint probabilities are zero. Since dv/dξ=a, the measured area change per volume change in the stated units must be

    H = E[sin(2ξ)] / E[a] .

The mean volume derivative is positive under this control, so a small radial adjustment can hold the mean volume exactly fixed. Stationarity would require a common α>0 with Z′=α(a′−Hv′). Already the sharp triple requires H=−βᵥ/α whereas the radial prediction is +1.094249. The pair gives +1.169801. The three corrected area slopes in table order are .032541, .111028, .014415. The choice of expectation, the common R, physical meaning of the two directions and availability of that rim control are hypotheses. These scores alone do not measure proper distances.

### Can imperfect directions rescue this interpretation?

Apply one common, source-independent angular error to one report with uniform azimuth and arbitrary cosine U in [0,1]. Write t,x,y for its first three Legendre means. Azimuthal averaging multiplies the respective Legendre moments of 2s−1 by t,x,y, as follows by expanding through degree three. No d-dependent selection is allowed. For the contrasts S−A, M−A and pair even minus odd, the first three moments before the error are the rows of

    P = [137/300   11/100   2/175]
        [ 17/48     3/80    0    ]
        [  5/36     1/20    0    ].

Take the differences of the corresponding mean logs above to give Z for each row. The two triple contrasts are linear combinations of the two drives. The pair row uses the mean binary response. Since the unblurred densities have degree at most three, ordinary Legendre integration gives the entire change, including the radial corrections at the blanks,

    a′ = P (t/2, 0, 0)ᵀ,      v′ = π P (3t/32, 5x/128, 7y/512)ᵀ,
    H₃ = (π/2)(1−17x/432)/(1+307t/810),
    H₂ = (π/2)(1−x/48)/(1+17t/54).

Let Rᵢ=(a′ᵢ−Hᵢv′ᵢ)/Zᵢ, using H₃ on both triple rows. All three must equal 1/α. The interval test proves either R_S−R_M>1/20000 or |R_pair−R_M|>1/20000. It covers [0,1] × [−1/2,1] in (t,x), discards boxes excluded by 3t² ≤ 2x+1 ≤ 3t, and uses y≤t for a lower bound on R_S. The latter follows from P₃(U)≤U. Thus errors below 1/40000 per ratio preserve a detectable spread. This is a required precision, without a sample-size claim.

**Controls.** A fixed U≈.5010077653 lets α≈31.19249, βᵥ≈−38.86174 fit all three raw contrasts. The independently fixed radial gains still fail. Conversely allow U on [−1,1] with density

    [1 + 3t P₁(U) + 5x P₂(U) + 7y P₃(U)] / 2.

Set t=.05, tune x≈−.00490420 to match the pair and mixed ratios, then tune y≈.00970199 to match the symmetric ratio. The absolute coefficient sum excluding the constant is below .25, so this is a positive distribution. It even favours the forward direction monotonically. The derivative of twice the density is 3t−10.5y+15xU+52.5yU², with minimum above .045. All three ratios agree numerically near .00111691. The reversal control programs the balance into a detector. Neither it nor the exclusion establishes which reading has geometric meaning. They test the shared calibration on this family, leaving open other assignments, entropy changes at the rim and surveys of only a subset of the cuts.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.cap_family` at repository root.
