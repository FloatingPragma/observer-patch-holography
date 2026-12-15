# A signed phase from local charged arrivals

**Two launch separations predict the same interaction.** At the next receiver a phase comparison would overstate it by about 23%. The displaced signal can then encounter the other mobile charge. Even the control with zero electric price returns an apparent interaction there.

[Terminal rates](phase_flight.json) · [Replay](phase_flight.py) · [Checks](test_phase_flight.py) · [Launch and distance calibration](price_distance.md) · [Two-lower recoil](folded_price.md)

## 2a · Four launches, one local yes or no

Use the twelve Level 4 holders in [path order](price_distance.md), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a calculated follow-up on registered links. The compensated launch, coherent phase settings with the matching electric writes, matched counts and terminal tests are supplied. No pulse changes the propagation. Both charges move.

Start a lower at end 0 or 11. Launch colour 1 from x=2 (2996), from x+2k (3028 or 3030 for k=1 or 2), or in an equal superposition with relative amplitude +1, −1, +i or −i. Observer y=x+n tests for colour 1 at n continuing counts from release, including waits. There is no reading of the lower. Receivers for n=2,3,4,5 are 3028, 3031, 3030 and 2985. Use fresh copies at every stop. The sharp launch from 2996 first arrives at n in each case, with probability above .03, as against zero on colour 2. Its first hits at 3028 and 3030 independently calibrate the two launch separations in front counts.

The receipt orders each stop's sharp rates by count from 0 to n, lower end, then start 2,4,6. Fringe rates at n use end, k, then phase in the order above. Include all attempts. Form

    Zₙ = (p₊ − p₋ + i(p₋ᵢ − p₊ᵢ))/2,      θₙ = arg(Zₙ₊₁ Zₙ*).

Z is the overlap of the two alternatives after projecting onto the recorded hit. An arbitrary positive detector gain and additive background per receiver cancel in θ if stable across the four settings. A launch phase offset fixed across receivers also cancels, even separately for each k and end. Mixing the two starts incoherently erases Z. This experiment reads a phase from intensities alone.

| Lower end | θ₂, k=1 | θ₃, k=1 | θ₃, k=2 |
| --- | ---: | ---: | ---: |
| 0 | .00925926 | .00925926 | .01851852 |
| 11 | .06481481 | .06481481 | .12962963 |
| 0, shifted field | −.00925926 | −.00925926 | −.01851852 |
| 11, shifted field | .04629630 | .04629630 | .09259259 |

The second preparation shifts every enrolled flux by −1 and closes it along the listed exterior path from 0 to 11. The short first increment predicts both held increments in radians. Subtract end 0 from end 11 and divide by k. Each gives **1/18**, independently predicted as w/6 by the recoil measurement with two lowers. The inferred cut coefficient is this difference divided by six, **1/108**. The conversion uses the registered charges and a small phase branch. A common constant gradient cancels. In the ideal units every Z used here exceeds .06 in magnitude. Errors ≤10⁻⁵ on each probability give an error ≤4 arcsin(√2·10⁻⁵/.06) < .001 radian on the end difference. This is a sufficient resolution, conditional on the phase settings.

## Why the second distance doubles the phase

While the charges stay in order on separate active bonds, the electric sum splits into one term per mobile charge plus a constant. For a rightward colour move its change Δ is −(1+2f)/108 with the lower on the left or −(7+2f)/108 with the lower on the right, f=0 or −1. On every contributing path through n=4 the lower evolves independently. For instance at n=4 the advanced launch from 6 hitting 6 can at most visit 7, on visit one or two. The lower from 11 cannot share that active contact. The slower launch moves on every visit. A lower from 0 stays behind both.

For a colour bond remove the scalar phase of the midpoint energy plus g=π/4. With h²=g²+(Δ/2)² the move amplitude is i b, b=g sin(h)/h, and the two stay amplitudes are cos(h) ± i(Δ/2) sin(h)/h. Their product is 1−b². Put r=(1−b²)/b². Divide Zₙ by the farther sharp hit probability b²ⁿ. This gives the ratio of the two arrival amplitudes since the lower is common.

* For k=1 the advanced launch loses exactly two visits. It must stay twice successively at x+2+j, j=0,…,n−2. The two extra midpoints there replace the first two of the slower path. The action difference is 2(j+1)Δ. The ratio is −r times the sum of exp(−2iℓΔ) for ℓ=1,…,n−1. Its phase is π−nΔ on the tested branch.
* For k=2 at n=3 the only route from 6 to 5 is stay, move left, stay. The ratio is −r exp(−6iΔ). At n=4 the three routes returning to 6 are four stays or one excursion on either side. They give r(r−2 cos(2Δ)) exp(−8iΔ). The real prefactor is negative in all tested cases, hence the phase increment is −2Δ.

The [test](test_phase_flight.py) checks these sums against the full 132-placement evolution, including every unresolved lower outcome. Constant phase and gain errors are tested separately.

## A stopping rule and its limit

Check |Z|² divided by the product of the two sharp rates where both are nonzero. It equals one for a common residual amplitude and can fall below one when unobserved alternatives become distinguishable. At receiver 2985 on count five, with the lower initially at 11, it falls to .99228 for k=1 and **.01087** for k=2. The short end difference from counts four to five is .06830 radian. Setting the electric term to zero in a changed-law control gives zero on all earlier comparisons but .01587 here. Exchange alone can bias the later reading. Unity in this check alone would not certify undisturbed flight.

The comparison resolves a signed action gradient per material front step. The two separations test its additivity. A static linear potential selected by the distant preparation could reproduce the early readings. The phase changes involve both receiver and stop count, and the separation is a path calibration. Identifying a unique spatial wave number, measuring a coupling at different physical momentum transfers, locating a charged onset and transferring these counts to an optical distance remain open.
