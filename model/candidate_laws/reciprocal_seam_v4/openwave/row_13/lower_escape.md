# Can the negative charge leave the positive pair?

**At any chosen write, the probability that L lies at least 100 links beyond both positives and the electric sum is within three rungs of launch is below .296 or .492**, respectively, for the two touching releases. All wall positions and every spacing within the positive pair are allowed.

[Receipt](lower_escape.json) · [Calculation](lower_escape.py) · [Native checks](test_lower_escape.py)

## 2a · The terminal comparison

Repeat the [two C,L,C launches](revival_gap.md) on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Holders 1557807086 through 1557804864 enrol places 4…449. Keep the [N or P parking](work_order.md#2a--three-live-stocks-from-each-inventory), incoming field −3 and charges +1,−3,+1 in thirds. Start before A and count each continuing write including waits through the repeated calendar A…G. At a preselected stop report the three occupied places, charge order and squared-cut sum in rungs of 1/108 radians per write. Count every trial, with no probes in flight. These are simulated follow-ups with supplied preparation, alignment and observation horizon.

| Touching places | Launch | Accepted places in C,C,L order | Symmetric C colours | Antisymmetric |
|---|---:|---|---:|---:|
| 220,221,222 | 5605 | 4,5,105 | < .190 | < .296 |
| 221,222,223 | 5598 | 4,6,106 or 5,6,106 | < .444 | < .492 |

For ordered places x,y,z let a=y−x and b=z−y. Subtract 5601 from the [electric sum](fringe_gap.md). For L,C,C it is −7(z−221)+27a+16b ≥1120 if a≥100. For C,C,L it is −7(x−221)−12a−15b ≤7 if b≥100. The three admissible triples have excesses +7,−5,0. None is within one rung of its launch. At distance ≥101 the closest electric sum falls short by 12 or 5 rungs, attained at 4,5,106. These are endpoint differences. The G link 45–46 is vacant on the launches and all accepted outcomes. At G the joint event with these layouts therefore has the same full active price comparison.

The accepted layouts themselves pass with certainty as independent preparations. And C,L,C at 28,141,142 or 29,142,143 gives exactly the respective launch price with **a positive** detached by 113 and the remaining pair touching. Those controls test discrimination. They make no assertion that the free release reaches these alternatives.

## 1 · Free return amplitudes bound a later hit

Fix a colour symmetry. Both the evolution and terminal test preserve the two sectors, with spectator colours acting as identities. Take x to be the freely evolved launch at the chosen write, y its normalized successful part if nonzero. The probability is |⟨x,y⟩|². Let F advance the next seven writes with the same common phase removed at every write. Its powers are conjugate to those at launch by the intervening evolution. Thus for the columns

    Lᵢ=Fⁱx,    Hᵢ=Fⁱy,    i=0,…,335,    m=336,

the Gram X=L†L is known from 335 launch returns. For an orthonormal basis V of all accepted layouts take Yᵢⱼ=V†F^(j−i)V. This includes interference between the two layouts in the second test. On calibration copies the [coherent bypass](free_return.md) with two quadratures and superpositions of the accepted inputs can read these moments. That reference is supplied. Here the law predicts them.

For any matrix Z with ‖ZZ†−I‖≤ε and positive weights w put C=Z diag(w) Z† and D=Z diag(1/w) Z†. Then

    √p ≤ ε + √(A B),
    A=tr(C X)/m,    B=λmax(Σᵢⱼ Dⱼᵢ Yᵢⱼ/m).

Indeed tr(LH†)/m=⟨y,x⟩. Insert ZZ† between L and H† at cost ≤ε since each has squared Frobenius norm m. Split the weights as √w and 1/√w in the two factors and apply Cauchy–Schwarz. Maximizing the second squared norm over the accepted input gives B. The weights in the calculation come from a regularized matrix square root and test mixtures. Only the residual and the two bounds enter the proof. Coherence between colour sectors cannot alter the mixture of their probabilities.

## Checks and resolution

Compute X on 181…261 with all charge orders. For Y use the two positives on 4…64, including their encounters, and L on 65…160. In this restricted calculation their electric slopes are 5,3 and −15. Replace the omitted contacts with electric waits. Use the [first and last changed visit bound](revival_gap.md#certifying-the-two-bounds) separately for every lag k. For a block of two inputs use Frobenius boundary norms. For a product column, sum the boundary probabilities from both factors before taking the square root. This covers any interaction after an exit, including paths that change order. The short replay checks the factorization against native generators. The receipt gives rounded upper estimates in calendar order starting before A, with columns even first launch, even second, odd first, odd second.

An absolute operator error eₖ on lag k adds at most

    (2/m) Σₖ eₖ |Σᵢ Cᵢ,ᵢ₊ₖ|

to A and likewise with D to B. Include calibration errors here if using measured returns. Terminal classification error is separate. No sampling accuracy is presumed.

Use [the same binary64 allowances](revival_gap.md#certifying-the-two-bounds) with phases checked to 10⁻¹³. At most 2345 writes at 10⁻¹¹ per write per column leave room in 10⁻⁷ per boundary norm and 10⁻⁶ per return, including the two product factors and both columns. For the Gram check m≤350, ‖Z‖_F<20 and .01≤w≤100. With u=2⁻⁵² and γ=32mu/(1−32mu), the product error in C or D is at most 100γ‖Z‖_F² < 1.1·10⁻⁷ in Frobenius norm. The computed unweighted residual is below 10⁻¹⁰. Use ε=10⁻⁶. Each exact scalar Gram has trace m, so the normalized trace error from that product is at most its norm error. For the two-stage sums the entries of C,D are below 101 in modulus and the return entries at most one. Even 10γ·101m per scalar sum leaves room in 10⁻⁴ on each bound including diagonal errors and the explicit two-dimensional eigenvalue. The test checks the unrounded estimates.

This controls a joint outcome at each chosen age. First passage, high-price flights, a detached C, [two large spacings around L](revival_gap.md), peak switch supply, the rest energy and persistence of the full nine-stock groups remain separate questions. The spacing, price and lag settings were chosen after exploration.

Run `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.lower_escape` in the repository environment.
