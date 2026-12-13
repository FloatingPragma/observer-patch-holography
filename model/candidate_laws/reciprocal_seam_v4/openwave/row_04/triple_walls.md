# Do three signals travel together after release?

**For this finite preparation, at any chosen count the probability that all three fit within six links exceeds .99284.** At count 800 all three are past the launch region and within six links with probability .94070. Change only the phase when two markers meet and the same joint rate falls to .02857. The three can carry a private sign that no two of the receivers can recover.

[Predicted frequencies and bounds](triple_walls.json) · [Construction](triple_walls.py) · [Checks](test_triple_walls.py) · [Earlier two-signal proof](walls.md)

## The observers and preparation

Take positions 147 through 194 inclusive on the [Level 4 guide](polarized.md), counting from zero. The 48 holders from 1335 to 214 compare continuing records, including waits. The four matchings in the receipt come from their native priorities. The segment was chosen for a short schedule and short change of basis. Keep all other contacts and faces parked. The wiring is from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, archive SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. These are simulated releases on that wiring.

First place three indistinguishable neutral uppers among vacancies with zero electric writes. Their supplied initial amplitudes have support only on the first sixteen seats, 0 through 15. Withdraw preparation support and repeat the registered visits freely. On fresh copies read the three addresses x < y < z once, at each requested stop. Use the raw path positions. Retain every trial.

| Continuing counts | Mean centre | Span ≤ 6 | Span ≤ 6 with x ≥ 16 | Same joint test on changed contacts |
|---:|---:|---:|---:|---:|
| 0 | 5.810 | .99823 | 0 | 0 |
| 160 | 10.750 | .99816 | .06829 | .05002 |
| 800 | 32.906 | .99799 | .94070 | .02857 |
| 1,600 | 22.667 | .99794 | .60176 | .03011 |

At 800 the stricter test with x ≥ 26 still gives .76790 versus .01727. No distant tail can explain this motion. The changed contact multiplies the doubly occupied column by −i during flight, leaving the single-marker exchange and total count intact. In particular it has exactly the same one-marker propagation. These are nominal probabilities. A preparation change of .0001 in vector norm changes a binary rate by at most .0002. This experiment tests repeated terminal comparisons. It does not assign a continuously observed trajectory.

**A signal held in common.** In a second preparation use the [balanced colour encoding](polarized.md#why-all-the-position-tests-transfer) on the same 200 holders. Leave 152 background holders outside the active segment parked. Keep the 68 lowers, four outside colours and balancing writes fixed. With colour 1 as background insert (222 ± 333)/√2 at the three marked addresses. The charges throughout the guide are now equal, giving zero internal writes. A swap of two markers fixes this symmetric vector. A swap of marker and background moves the address. Therefore the full motion factors into exactly the same address calculation and an unchanged private signal.

With common colour charts each marked holder reads the sum or difference of 2 and 3. Multiply the three reported signs. This gives the encoded answer with certainty, jointly with the position reports above. Any two signs are uniform in both preparations. Retaining an unread copy of the common colour leaves positions and two-sign frequencies unchanged and halves the joint success for the right answer and close positions. This test establishes a shared answer. It supplies neither three individually labelled trajectories nor an identification of a charged baryon.

## Both walls and all three contacts

The [priority identity](../calibration/INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts) gives D U = V D with D a prefix of 64 turns, U the original four-count sweep and V the even then odd sweep. Use D only to construct the amplitudes. Set N = 48. Use the [two-body gate and end identities](walls.md#the-exact-waves-with-both-ends-present) with

    σh = 1+i−h,   z(h) = (h−1)(h−1−i)/[h(h−i)],   μ(h) = (h−1)/h
    f_h(2j+p) = z(h)^j [(h−1−i)/h]^p,   p = 0,1
    S(h,k) = (h−k+1)/(h−k−1),   L(h) = (h−i)/(h−1).

Given labels a,b,c, independently reflect any subset, then permute. On ordered addresses sum the resulting 48 products of the three f factors. Multiply each by L of each original reflected label and by the following factor for each pair in its resulting order

    g(h,k) = (1−1/(h−k))(1−1/(σh−k)).

Exchanging consecutive labels multiplies the coefficient by S(h,k), cancelling the defect of a doubly occupied serviced pair. A matching has at most one such pair for three markers. The spectator factors agree across the two terms. Reflection at the first coordinate multiplies the coefficient by L(h) since g(σh,k) = g(h,k). At the last coordinate each earlier k contributes the additional ratio S(k,h)S(σh,k). Thus the missing exterior gates act as identity when the following end equations hold

    z(h)^N = ∏_{k≠h} S(k,h) S(σh,k),   h = a,b,c.

The factor is unchanged upon reflecting k and inverted upon reflecting h. Both boundary cancellations still hold when the other end is occupied, by applying each cancellation with that opposite coordinate fixed. The sweep multiplier is ∏ μ(h)²/z(h), invariant under the permutations and reflections.

## Existence of the ten columns

Take real t,d,e with a = −1/2−d+it, b = 1/2+i(t−e), c = 3/2+d+it. Write B = S(σc,a)S(σc,b). The c equation after clearing a small factor and the product of the three equations give

    d+ie = (2+d+ie) z(c)^N / [S(a,c) B],
    P = [z(a)z(b)z(c)]^(N/2) / [B S(σb,a)],    P² = 1.

The involution h ↦ 1−conjugate(h) interchanges a and c and fixes b. It sends z and simultaneous S factors to their inverse conjugates and commutes with σ. Hence the a equation follows from c and |P| = 1. Requiring Im P = 0 suffices. In the product, direct pair factors cancel and the reflected factors occur twice. The remaining b equation follows by division.

For j from 1 to 10 start near the solution of

    N [atan(t/1.5)+atan((t−1)/1.5)] − 2 [atan(2t−1)+atan(t−.5)] = jπ.

The root finder only centres a box. Use half-widths 10⁻⁷⁸, 10⁻⁸³ and 10⁻⁸³ in t,d,e. At 135 decimal digits the interval calculation checks opposite signs of Im P on the two entire t faces and of the real and imaginary residuals of the first equation on the d and e faces respectively. The rectangle intermediate value theorem gives a simultaneous zero in each box. The interval products and coefficients have finite nonzero enclosures. The small d+ie must be retained for reflection. The ten phases differ by more than .001, hence the exact normalized columns are orthogonal by unitarity. Direct propagation through the original four matchings also checks the normalized numerical residual below 10⁻¹¹.

## A bound independent of elapsed count

Let M contain the ten normalized columns transported by D† to the original order. Choose a unit vector c maximizing the computed squared weight of Mc on z < 16. Truncate to that support and renormalize for the actual launch. Its distance to Mc is .01547213. The proof needs only the measured distance, so numerical optimality of c is immaterial.

At each offset r = 0,1,2,3 advance M by r layers. Keep rows with z−x greater than R, giving T. A Cholesky factor of bI−T†T with residual below 10⁻¹³ checks the squared tail bound b in the receipt. After m complete sweeps the exact coefficients have changed only by unit phases. The launch remainder preserves its norm. At every count 4m+r, including all reflections,

    P(span > R) ≤ (launch distance + √b + .0001 + .000001)².

| R in links | 4 | 6 | 8 | 10 |
|---|---:|---:|---:|---:|
| Uniform lower bound for remaining within R | .93380 | .99284 | .99891 | .99960 |

The numerical allowance assumes ordinary binary64 arithmetic after interval evaluation. Each rounded coefficient and one-site factor has relative error below 10⁻¹⁵ over the full box. Each of 48 product terms has magnitude below 100. Allow 2 × 10⁻¹² error per product and 5 × 10⁻¹¹ in their sum beyond the product errors. Dividing by a norm above ten gives less than 2 × 10⁻¹¹ per coordinate before normalization adjustment. Across 17,296 coordinates and ten columns, allowing a factor of two for normalization and fewer than 112 two-entry turns per column, the matrix error stays below 3 × 10⁻⁸ in norm. Apply this once to the launch distance and once to the tail amplitude. The ten-by-ten Gram matrices use an added 10⁻⁸ on b, larger than the dot-product error of 10⁻¹⁰ per entry and the factor residual. The remaining allowance covers the finite norms and combinations. The all-count result assumes unchanged gates and clocks, with no accumulated hardware drift.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$p.triple_walls"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_triple_walls"
~~~
