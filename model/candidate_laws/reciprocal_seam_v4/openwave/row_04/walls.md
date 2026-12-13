# Can a moving pair stay close even after reaching an end?

**At any chosen stop, the probability of two occupied reports within four links exceeds .99643.** This holds for every nonnegative integer count on the finite 200-holder guide. It includes the two moving launches, waits between visits and wall encounters. All reports count. No output alignment, accepted-outcome filter or intermediate observation is required.

[Receipt](walls.json) · [Reflected waves](walls.py) · [Checks](test_walls.py) · [Same launch and independent impulse comparison](../row_02/packet_kick.md)

## The address reading

Use the same Level 4 path from holder 4174 to 175, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. The enrolment and priorities are archival. This is a simulated preparation and release of two identical neutral uppers among vacancies, zero field and fixed exterior. It assumes continuing coherent comparisons with that same order throughout.

Use the target at index 100 with width .034 and kick 0 or ±.06 in the [impulse protocol](../row_02/packet_kick.md), including its fixed inverse prefix before release. At count 5m+r, each holder reports occupancy after its own continuing counts, including waits. Five matched counts make a sweep. For reports x<y in path order record y−x and (x+y)/2. Every stop uses fresh copies.

| Input | Centre at release | Centre at 160 | Within four at 160 | Within four at every chosen count |
|---|---:|---:|---:|---:|
| Unpushed | 100.50039 | 100.49664 | .998415 | >.99834 |
| +.06 | 100.63285 | 99.64164 | .998367 | >.99643 |
| −.06 | 100.36838 | 101.34662 | .998493 | >.99643 |
| Changed contact, unpushed | 100.50039 | 100.16553 | .504267 | — |

The displacements in opposite directions use each launch's own initial centre. **The rare wide pairs cannot explain them.** Score (x+y)/2−100 for a close report and zero otherwise, retaining every trial. Relative to the full centred mean, the change in this score between stops differs by at most 2×100×.00357=.714 links. The preparation radius below changes the full mean at either stop by at most .02 links by Cauchy. Both signed motions therefore retain more than .22 links of displacement in the close score.

The control changes only the phase of two occupied neighbours on a serviced bond from 1 to −i during flight. It preserves the one-upper response and upper count. On registered v4, increasing the aperture to six and eight links gives lower bounds .99928 and .99959 respectively on all three launches. These statements concern terminal comparisons. They give neither a continuous trajectory nor perpetual directed motion on a finite guide.

## Do the two positions still carry a private answer?

**Yes, on a separate colour preparation.** Use the [balanced colour guide and symmetric encoding](polarized.md#the-same-200-observers) with precisely the same holders, priorities and five-count sweep. The Level 4 archive SHA-256 is `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. Place colour 1 on the background, choose the two marker positions with the same spatial amplitudes and keep all 199 internal readings zero. Every active holder has charge +1 in thirds. Hold the [68 lowers, four colours and compensating exterior writes](polarized.json) fixed, with faces parked. This changes the preparation from the neutral trial. It requires a shared colour chart, coherent launch and local terminal readers.

Use the logical basis 22 and 33. For either choice of logical basis word or either private sign in (22 ± 33)/√2, read background versus marker and the marker answers together. In the word test both marked holders report the chosen colour. In the sign test both read the local sum/difference basis of colours 2 and 3. Multiply their signs. Each individual sign is fair and the product gives the answer with certainty. Record the addresses of the two markers regardless of their answers.

For a fixed symmetric internal vector insert it at the marked sites in order. Every enrolled swap acts on their positions alone. Equal charges cause zero field change and a swap within the pair fixes its symmetric vector. Thus the [exact exchange identity](polarized.md#why-all-the-position-tests-transfer) passes through the inverse prefix and all subsequent visits and waits. The address distribution is the one above **jointly with the correct private answer** at each chosen count. This gives probability above .99643 for a correct answer within four links, including the two moving launches. The same signed displacement above .22 links from release to 160 holds when the score also requires a correct answer. Direction here is a comparison of means at those two stops.

As a control retain an unread copy of the common colour without any position record. The two sign marginals and all position statistics stay the same. The probability of the correct sign jointly with close addresses becomes exactly half the close probability. The .0001 allowance applies to the spatial launch. The internal encoding and matching readout are ideal. This implication supplies no independently marked identities for the two members, physical rest price or independent selection of the exchange law.

## The exact waves with both ends present

The [priority identity](../calibration/INVARIANT.md) gives D U = V D, with U the registered sweep, V the even then odd sweep, D the prefix of 664 gates ending just before an even layer. D† is the supplied preparation. Write N=200. Extend the [ordered wave construction](../../research/strings/README.md) to complex labels

    w(h)=(h−1−i)/h,   z(h)=(h−1)(h−1−i)/[h(h−i)],   μ(h)=(h−1)/h
    f_h(2j+p)=z(h)^j w(h)^p,   p=0,1.

On x<y sum products A(h,k) f_h(x) f_k(y) over both permutations and independent reflections σh=1+i−h. The following ratios determine the coefficients.

    A(k,h)/A(h,k) = S(h,k) = (h−k+1)/(h−k−1)
    A(σh,k)/A(h,k) = L(h) = (h−i)/(h−1)
    A(h,σk)/A(h,k) = L(k) z(k)^N.

To see the first, a single even layer maps f_h(x) to μ(h) f_h(x−1). At an occupied neighbouring pair the product of those answers differs from the unchanged pair by the common cell factor times i(1+h−k)/(hk). Adding the exchanged term cancels the defect exactly. The odd layer gives a second translation on the infinite path. The sweep multiplier λ = μ(h)² μ(k)² / [z(h)z(k)] is unchanged by swapping or reflecting either label.

For the finite path the even layer has all its bonds. The odd layer omits (−1,0) and (N−1,N). After the even layer require equality of either endpoint's amplitude with its exterior neighbour's while fixing the other occupied report. The would-be gate then acts as identity. On the left the difference brings a factor μ(h)(w(h)−1)/z(h), on the right the same factor times z(h)^(N/2), up to sign. Cancellation against the reflected term gives the two L rules since z(σh)=1/z(h). This includes having one report at each end, where each reflection condition also holds with the opposite coordinate at its exterior neighbour.

Take h=−d+it, k=1+d+it with d,t real. Set a=σh, b=σk, s=S(h,b), u=z(k). Then z(h)=1/conjugate(u), |s|=1. The required simultaneous equation is

    D₀ = d/(1+d) = s u^N.

Indeed the coefficients in order (h,k), (k,h), (a,k), (k,a), (b,a), (a,b), (b,h), (h,b) are

    1, D₀, L(h), L(h)/s, L(h)L(k)/s, D₀ L(h)L(k)/s, D₀ L(k), D₀ L(k)/s.

Substitution gives all three ratios, using also D₀ z(h)^N=1/s from conjugation. Since s and u are nonzero throughout the boxes below, d at a root is nonzero and the inverse ratios exist. Dropping d from the equations on grounds of its size would lose the right wall.

For each j=1,…,20 locate a centre t near a solution of

    N[atan(t)−atan(1−t)] − 2 atan(2t−1) = πj.

These are only guesses for placing rectangles. In a box of half-width 10⁻³⁸ in t and 10⁻¹¹⁰ in d around (t,0), interval arithmetic checks opposite signs of Im(s u^N) on the two t faces. On the entire box |s u^N|<10⁻¹¹⁰/2, so Re(s u^N)−d/(1+d) has opposite signs on the two d faces. The rectangle intermediate value theorem gives an exact zero. Equivalently, orient the two components to point inward at the corresponding faces, add the resulting vector and clip to the rectangle. A fixed point exists by Brouwer and has both components zero. The interval calculation evaluates the eight coefficients using s u^N, avoiding a formal reverse ratio with a pole at d=0. These finite modes have unit-modulus multipliers by unitarity. The proof needs neither their completeness nor a lower bound on any spectral gap.

## Turning a finite launch into a lifetime bound

Let M have these exact waves as columns, scaled by the fixed divisors in the calculation. Choose coefficients c from the numerical overlaps at launch. Let η bound ‖v−Mc‖ for the original aligned launch. A wrong choice of c would only enlarge this residual. After m sweeps the corresponding expansion uses coefficients λⱼᵐ cⱼ with exactly the same magnitudes. The remainder retains its norm. No approximate phase is ever raised to an unbounded power.

Let B=Uᵣ D† M where Uᵣ applies the first r raw layers, r=0,…,4. Restrict B to rows with y−x greater than the aperture and call that matrix T. A single finite calculation gives

    P(far) ≤ (η + √[ |c|ᵀ |T†T| |c| ])²

where all absolute values are entrywise. This is the triangle inequality on the residual and then on the finite Gram sum. It works at every m including m=0. The aligned version uses B=M. The central residual norms are .00005163 or less without the push and below .018375 for both signs. The bounds include .0001 additional preparation error in vector norm from the numerical launch, and .000001 for numerical allowances in the total amplitude. Exact recurrent gates and clock matching remain assumptions.

### Numerical allowances

The source is the binary64 launch in the impulse replay, up to the stated preparation tolerance. Root enclosures and the eight product factors use 70-digit interval arithmetic. Each rounded one-coordinate factor is checked within 10⁻¹⁵ relative complex error against its entire enclosure. Evaluate D₀ as s u^N to retain that relative accuracy. For the following finite arithmetic assume ordinary binary64 operations and sums, including complex dots. Even allowing 10⁻¹² absolute error per complex product of modulus below 40 and summation error of the same total order, eight terms divided by a fixed divisor above 5 give entry error below 10⁻¹¹. On 19,900 coordinates this costs less than 2×10⁻⁹ per column. Each subsequent two-entry turn costs below 10⁻¹⁴ in norm for a unit column by the sum and difference formula. There are fewer than 900 turns in the prefix and partial sweep. With Σ|cⱼ|<5, the launch residual uses less than 2×10⁻⁸ for these errors.

For the far amplitude a cross-Gram error contributes at most twice the product of the two weighted sums of norms, plus the squared error sum. The first sum is at most √20 times the square root of the absolute Gram sum by Cauchy and its diagonal. Thus using a factor √20 on the **far** column allowance suffices even without any sign cancellations. This still uses less than 10⁻⁷ in total. Each 19,900-entry dot product has absolute error below 10⁻¹⁰ times the two column norms by the usual binary64 product and addition bounds. The same diagonal argument makes the relative error contribution to the absolute Gram sum below 20×10⁻¹⁰. The much shorter residual combinations, norm sums and final arithmetic fit inside the remaining allowance. These are numerical bounds under the stated arithmetic, with no allowance for a systematic change of the gate on each sweep.

The experiment certifies a prepared neutral pair on this guide. A general launch, a different schedule, a charged pair coupled to its links, a physical binding price and an independent selection of the exchange rule remain outside the implication.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$m.walls"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_walls"
~~~
