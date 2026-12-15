# Can the two end observers detect spreading at a single stop?

**Count 9 is the first such stop.** After a packed release the probability
that 1557806156 and 1557806862 both report occupancy at that count exceeds
195 per million on every admitted preparation. The left edge at release
need never be identified. One preparation in each inventory prevents this
reading at every count from 0 through 8.

[Design and pilot](packed_release_design.md) · [Integer witnesses](packed_release.json) ·
[Proposal](packed_release.py) · [Independent arithmetic](verify_packed_release.py) ·
[Signed controls](test_packed_release.py)

## 2a · What the two observers compare

Use the [open-tail release](open_tail.md) on Level 202, radius 7,904,
`20261203-electric-seams-v1`. Here are the holders in path order and the
priorities of the links between consecutive holders.

    1557806156 1557806145 1557806147 1557806144 1557804672 1557804864
    1557804352 1557806464 1557806848 1557806851 1557806850 1557806862
    44 45 47 23 21 29 27 25 4 5 43

Park the faces and the companion at 1557806159, upper on N and lower on P.
The exterior is zero. In charge thirds the entering cut is 0 on N and −3
on P. Add the successive charges to obtain every cut, ending at zero.
Keep six positives, one upper and two lowers on N, two uppers and one
lower with six positives on P. Charges are +1, 0 and −3 respectively.
A vacancy also has zero charge and reports empty.

Supply a normalized density operator supported on the direct sum of
occupancies 0–8, 1–9, 2–10 and 3–11, separately for either inventory.
Keep all allowed stock orders, internal colours and coherences, including
entanglement with a spectator. A supplied two-outcome preparation check can
project onto that whole sum or its complement, revealing only acceptance.
Record rejects separately. The bound is per admitted copy. The source,
check, alignment and occupancy readers are apparatus assumptions.

At release each observer starts at zero immediately before A. Count each
continuing record including waits. Match the trial and completed count.
The supplied [v4 order](../../SPEC.md#which-clock-and-which-order) repeats
A (8,4,0), B (9,3,7,1), C (6,10,2), D (5) in left-link indices.
Compare the two bits once, retaining 00, 01, 10 and 11. Score only 11.
Use fresh copies without intermediate reports, resets or selection.
For a mean, hide an independent uniform choice from the source and use the
same ensemble for every choice.

| Input | Completed counts | Verified lower bound | Strict floor per million |
|---|---|---:|---:|
| Unrestricted [parent](span_window.md) | 0,1,3,5,7,9,11 | 17697475811/7696581394432 | 2,290 |
| Packed | 9 | 107355653/549755813888 | 195 |
| Packed | 3,5,9 | 25644586051/3298534883328 | 7,770 |

The first row is a regeneration check. The last row is a separate average.
A positive mean alone identifies no successful appointment. The fixed result
guarantees neither a hit on one trial nor a bound at every later stop.

## 1 · From a visit to pattern probabilities

Use the [local Hamiltonian](../../SPEC.md#the-local-comparison)
H = Σ E²/108 + g Σ (I−S), with g=π/4, the first sum over all internal links
and the second over the matching. Swapping a,b translates its cut by
q(b)−q(a). Prefix sums on the path fix the other cuts. This involution
preserves the two local divergences, and disjoint exchanges commute.
Group each active electric term with its exchange and leave each inactive
term as a phase. These factors commute. In the native calculation
[block](../../research/contact_price/release.py) subtracts the incoming
electric price from both diagonals in each input column of the local
exponential. The full incoming phase paid once per visit restores it and
pays every idle link. The signed colour turn uses phase −i on odd exchange.

Follow the [span overlap argument](span_window.md#1--a-bound-that-allows-interference).
Retain vectors of internal amplitudes in the 220 orthogonal patterns of
three vacancies. Equal occupancies preserve their pattern mass. A mixed
link couples a pair with conserved mass m. For the two cuts E,E′ the
transfer probability is (g sin(w)/w)² with w²=g²+((E′²−E²)/216)².
The cut ranges are −6…6 on N and −6…3 on P. A mixed swap changes a cut
by at most three so the squared difference in price units |E′²−E²| is at
most 27. Thus w² ≤ (11/14)²+(27/216)². With g>157/200 and
sin(w)/w ≥ 1−w²/6 the probability exceeds 24/49. Decreasing sinc from
w=g gives at most 1/2. Stay and transfer each have norm at most 5/7.
Within either block distinct words have distinct outputs by identity or
the invertible signed swap. The colour register travels isometrically
on a vacancy transfer. Orthogonality within a block permits interference
between the two blocks feeding one output.

For any incoming mass u and outgoing mass z of this pair take the
complementary projections P and R, pulling the latter back through the
gate. Then ‖PR‖ ≤ 5/7. The stacked map x ↦ (Px,Rx) times its adjoint
has diagonal norms at most one and off-diagonal norms at most 5/7.
Hence (m−u)+(m−z) ≤ (1+5/7)m. Equivalently u+z ≥ 2m/7.
This holds with an untouched reference and by linearity for mixtures.
Every physical history therefore satisfies the following constraints.
Feasible masses need not describe any physical history.

### Replaying the certificate

[span_window.system](span_window.py) starts at its first argument stop.
Include a zero-cost stop at release for both packed problems. ABCD ABCD A
gives 25 gates and 26 slices. Visits 3, 5 and 9 end at slices 10, 14 and
25. Give unit cost at the actual stops to all 120 patterns with both ends
occupied. This sums terminal probabilities on the same evolution.

Use nonnegative masses p with Ep=b and Gp≤0. Traverse gates in printed
order and vacancy triples in lexicographic order, zero based. At equal
occupancy append the equality before minus after. At a mixed pair visit
only the left-vacant representative a with partner b′. Append the same
equality for their sum. For u in (a,b′) before and z in (a,b′) after,
in that nested order, append −5u+2v−7z≤0 with v the other incoming mass.
Each gate has 130 singletons and 45 pairs. Append the release unit sum
last, the only nonzero right side. Conservation normalizes every slice.

The receipt lists increasing [index, integer] pairs, omitted weights zero,
for 4,376 equalities y and 4,500 inequalities w≤0. With M=2⁴⁰ and the
unaveraged cost c, form d=Mc−Eᵀy−Gᵀw. Then

    M c·p ≥ b·y + Σ_t min_{i in I_t} d[t,i] = B.

Indeed w·Gp≥0 and each slice is a probability distribution. At release
I₀ contains just indices 0, 9, 54 and 219. The other 216 masses vanish
by preparation. All later minima include all 220. Both checks use Python
integers and require 10⁶ B > floor × M × number of actual stops.

HiGHS proposes rounded weights only. A second solve imposing one zero
sum on forbidden initial patterns and using unrestricted minima gives
214711319/1099511627776 and 25644586051/3298534883328. It shares the
solver, vacancy matrices and lemma. The unrestricted fixed-9 relaxation
returns zero, inconclusive about a physical zero. The [bit verifier](verify_packed_release.py)
imports only the standard library. It reconstructs the schedule from
priorities, sorts nine-bit occupancies by site order and builds each
transition and cost independently. Both implementations use the same
guide, inequality and witness format. This is a second calculation by
the same author. Varying valid proposals need only clear the strict floors.

### Why earlier stops fail

Use the stock word C,C,U,C,C,D,C,C,D on N and C,C,D,C,C,U,C,C,U on P
at 3–11 with a permitted determinant colour vector. C denotes a positive,
U an upper and D a lower. Start with that occupancy and at each link take
the union of all stays and all swaps. The successive set sizes at counts
0…9 are 1,1,1,2,2,2,5,6,6,14. Their leftmost possible sites are
3,3,3,2,2,2,1,1,1,0. A nearest-neighbour route must cross 3→2 at
C on 3 or later, 2→1 at B on 6 or later and 1→0 at A on 9 or later.
This rules out every earlier fixed count. The positive direction uses
the dual since reachability alone allows cancellation.

## Controls and resolution

[Native Python checks](test_packed_release.py) use [extension](open_tail.py)
with 55,440 stock words and five signed colour components in each inventory.
They check both boundaries, the swap permutation and cut translation at
each link, and unit mass within 2×10⁻¹² through count 10. The table gives
computed probabilities rounded to six decimals. The coherent coefficients
in left-edge order are (1,−1,i,−i)/2. The mixture weights edges 0 and 3 equally.

| Input | Left at 9 | Right at 9 | Joint at 9 | Joint mean |
|---|---:|---:|---:|---:|
| N edge 0 | 1 | .456837 | .456837 | .235461 |
| N edge 1 | .845568 | .776857 | .656885 | .334206 |
| N edge 2 | .744192 | .891770 | .663648 | .262869 |
| N edge 3 | .124998 | 1 | .124998 | .041666 |
| N coherent | .678689 | .781366 | .475592 | .218551 |
| N mixture | .562499 | .728418 | .290917 | .138564 |
| P edge 0 | 1 | .515625 | .515625 | .255208 |
| P edge 1 | .819896 | .739139 | .606017 | .312168 |
| P edge 2 | .668482 | .878286 | .587119 | .237357 |
| P edge 3 | .124448 | 1 | .124448 | .041483 |
| P coherent | .653207 | .783263 | .458302 | .211554 |
| P mixture | .562224 | .757813 | .320036 | .148345 |

At release the mixture has marginal product 1/4 and joint zero.
Count 10 repeats the joint readings because B touches neither end.
With only g set to zero the electric phases preserve every occupancy
sector, so the packed joint probability is exactly zero at every count.
An unrestricted spanning input would keep its hit. A moving control
with g=π/40 on edge 3 gives about 2.33×10⁻⁷ at 9 on either inventory.
The floors depend on the exchange setting. The samples check the
implementation. Universality comes from the inequalities.

Assuming correct support and timing, require absolute errors from readout,
record matching and finite sampling summed across live and paused arms
below .000195 or .007770 respectively. Equal budgets strictly below
.0000975 or .003885 per arm suffice. Numerical replay tolerances measure
floating arithmetic only. These budgets determine no trial count.
The launch premise does not carry to arbitrary late windows. A wide span
can coexist with colour binding. It establishes neither singlet loss nor
irreversible breakup. OW-13 is Partial and filing is on HOLD.

## Source and replay

Source revision `5c3af9de4edf9656da97099ad378edd724cd32b4`.
The receipt hashes local parent files by bytes. [Route](../../research/common_source/motion.py)
uses the [enrolled path](../../research/tie_code/path.py) and gateway priorities.
The manifest reference inherited through open tail and its threshold receipt
matches a direct SHA-256 of the [public run manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/manifest.json),
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
No mounted archive was hashed. The CI Collider at
`ea5ed60b0e1f907b39516e0fbf235a18948c94aa` supports enrollment and journal
checks. Its journal tip is a separate clock. No supported operation for
the signed packed v4 release and joint terminal measurement was identified.
There are no Collider detector trials here.

From a clean checkout with Python 3.12 and model test dependencies, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
R=model/candidate_laws/reciprocal_seam_v4/openwave/row_13
M=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
python -B -W error -m "$M.verify_packed_release" "$R/packed_release.json"
python -B -W error -m "$M.packed_release" --check
python -B -W error -m pytest -q -s -p no:cacheprovider -o consider_namespace_packages=true \
  --pyargs "$M.test_packed_release" "$M.test_span_window" "$M.test_open_tail"
~~~

To regenerate separately use `python -B -W error -m "$M.packed_release" --solve "$(mktemp -d)"`.
An existing receipt is never replaced.
