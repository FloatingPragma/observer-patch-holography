# Does the bound survive the actual order and both ends?

**Yes, on two three-stock tests.** Keep the registered seven-write order including every electric wait. Allow all wall returns, exchanges and changes of charge order. Each prediction is for **one freely chosen stop** on fresh, unmonitored copies. It gives no first-passage probability.

| Released at the same addresses | Terminal comparison | Any stop through | Probability below |
|---|---|---:|---:|
| C,C,L touching | All three mutually at least 186 links apart | 10,000 writes | .000005761 |
| C,L touching and one coherently spread U | C and L at least 292 links apart | 10⁷ writes | .000000410 |

[Calculated enclosures](work_order.json) · [Runner](work_order.py) · [Independent checks](test_work_order.py) · [Alternating calculation and single-site proof](work_cycle.md)

## 2a · Three live stocks from each inventory

Remove the parked companion (1557807087) from the start of the [registered list](front_gap.json) and number mobile places from zero. Take mobile 4…449 (file indices 5…450) from 1557807086 through 1557804864 on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Enrol those 445 links. Sorting the recorded priorities gives the original layers on every one. Park faces, companion and other stocks as in the [two-stock test](work_cycle.md). Charges in thirds are +1 for C, −3 for L and zero for U or a vacancy. The companion is an upper on N or a lower on P. Count matched continuing records since release, including waits. Alignment, long clock horizons and sharp boundary readings are supplied for these simulated follow-ups.

* **Three charges.** Park one L on the left on N, none on P. Including the companion the entry is −3 in thirds. Park the remaining four positives and one or two uppers on the right. Put positives C and a lower L at 220,221,222 (1557806667, 1557806666, 1557806669). Any ordering and colour correlations are allowed. Read the three occupied places. A detached single beside a close pair fails this particular detector.
* **A neutral third member.** Enter at +1 by parking one C on the left on N or four on P. Park the other inactive stocks on the right. Put C,L at 220,221 in either order. In this arm include one upper U with equal amplitudes on all 444 other sites. For every pair layout this embedding intertwines the [native generator](../../SPEC.md#the-local-comparison) with the pair alone. The electric readings agree, charged hops permute the available neutral seats and every neutral exchange fixes their uniform sum. This also preserves the active price. Measure the distance d between charges. Since d≤445, the second probability bound gives mean d below 291.000064 and [absolute net mean switching work](work_cycle.md) below 11.20 radians per record. Preparation costs remain separate. A sharp U at one site fails the intertwining check.
* **Timing control.** At entry +1 release just one C at 220. Park the extra inactive stocks with the same entry, including one U on the left on N. Its return probability at write 70 is .024628532. Dropping the electric waits between active contacts on this single path gives .007329686. A total uncertainty below .008 per probability distinguishes these predictions. In this control the code retains an overall endpoint phase irrelevant to this probability. For the actual timing the tests compare complex amplitudes for three adjacent starts at three stops, to 2×10⁻¹¹. They include the phase differences between launch columns.

## 1 · Why timing changes the electric slope in the calculation

Fix the left-to-right charges. If a rank changes the field from e to e+q, moving it one place right changes the electric price by b=[e²−(e+q)²]/108. The electric price is therefore a constant plus the sum of b times place over ranks. In CCL the possible |108b| are 3,5,9,11,15,21,27. In CL the slopes are −3/108,+3/108 in either order. Away from an occupied active contact the step equals the tensor product of individual moves at those slopes.

First extend the contact order to the whole line, assigning any permitted exterior appointments. Let contact j at sites j,j+1 occur at physical count tⱼ mod T, indexed from zero. Each link is served once per period T and adjacent times differ. Assign that contact in sweep l the integer depth 2l+hⱼ with

    hⱼ₊₁−hⱼ = sign(tⱼ₊₁−tⱼ),      τⱼ = tⱼ − T hⱼ/2.

Every next visit along either output increases depth by one. Its elapsed record count from gate i to gate j is T/2+τⱼ−τᵢ. At a gate split the position phase into two half steps around the same two-by-two matrix with diagonal c,c̄ and off-diagonal is from [the single charged step](work_cycle.md#one-slope). On an intervening site x these halves and all waits contribute exp(−ibx(T/2+τⱼ−τᵢ)). The extra phase is a difference of gate phases since one can set

    χⱼ₊₁−χⱼ = b(j+1)(τⱼ₊₁−τⱼ).

Thus for fixed endpoints all interfering paths have the same extra phase. The first and last gate and the outer waits are fixed by the starting site, ending site and clock interval. They give only endpoint factors. From the first gate to the last, the depth paths are exactly the alternating paths. Every connection goes forward in actual counts. If no contact is reached the single stays put.

For each individual propagator entry this leaves the alternating calculation with **phase slope β=Tb/2 and unchanged transfer s and c evaluated at b**. The number of alternating gates for that entry is at most the elapsed writes. No physical clock has been replaced by depth. Different entries can require different depths.

## 1 · A finite bound on propagation including both walls

For the [two translated columns per site](work_cycle.md#one-slope), use D=325 and the above β in the recurrence and translation phases. Reversing b gives the same magnitudes by alternating conjugation. Interval arithmetic at 430 decimal digits bounds the column residual by ε=10⁻⁴⁹ and distinct overlapping phase chords above 1/2000. Put η=(8D+6)4000ε. With fⱼ the two-component norm at site j of one normalized column, the propagator on the whole line through any interval of at most n writes differs from its width-L band by at most

    ρ(L) = 4 Σ_{y−x>L} fₓfᵧ + (2n+1)[η+2n(1+η)ε].

Indeed at each depth k the alternating operator differs from V Zᵏ V* by at most η+2k(1+η)ε by telescoping. The entrywise approximation therefore holds also for the varying depths. Sum absolute values outside the band by row and column. The column product has two signs and two directions, and the actual kernel has at most 2n+1 possible entries per row or column. The first term is below 5×10⁻¹³, 2×10⁻¹⁹ and 10⁻³⁰ for L=92,145 and 444 respectively.

Here is the wall correction. Replace either or both crossings beyond places 4 and 449 by the true electric waits. Denote propagators with neither, left only or both crossings blocked by F, A, H. Each one-step difference B at a wall has norm ≤2 and support on its two sites. The two walls have disjoint supports. In expressions below a sum over insertion times uses the indicated propagators before and after each insertion.

* Inside the path discard the rows of H−F more than L from both ends at norm cost ≤2nρ(L). Use H−F=Σ F(B_left+B_right)H. Discard the corresponding columns at the same cost by reversing the expansion. Only two end strips remain on each axis.
* From the left strip to the right strip use the ordered expansion
  `H−F = Σ F B_left A + Σ H B_right F + Σ H B_right F B_left A`.
  The first two terms cost at most 2nρ(L) each because the strips are farther than L from the opposite wall. The last costs at most 2n²ρ(444) since the wall supports are 445 apart and there are at most n(n−1)/2 ordered times. Reverse the roles for the opposite block. The norm of the two off-diagonal blocks together is their maximum.
* Keep both same-end blocks. Each has width L. Trim F to width L. Thus on the physical path an operator of width L approximates H with error at most δ=(1+8n)ρ(L)+2n²ρ(444).

## From a single to repeated encounters

Embed each ordered charge word separately in unrestricted position coordinates. Use the product of the corresponding single propagators including the common electric phase. At any active meeting the discrepancy between a physical step and this product has norm ≤2 on the normalized input. **Every output in the discrepancy still has at least two coordinates within one link**, even if the product gives a coincidence or a reversed pair. Re-expand the physical amplitude at the terminal stop as the freely propagated initial vector plus each such difference followed by independent propagation. This exact identity contains all collisions without measuring when one occurred.

For r charged ranks the product of width-L approximants has error ≤(1+δ)ʳ−1, uniformly over all word orders. It cannot take any of those close pairs to positions all mutually at least 2L+2 apart. Including the initial close pair therefore bounds the terminal probability by

    [(1+2n)((1+δ)ʳ−1)]².

The two rows use (r,L)=(3,92),(2,145). The bounds are theoretical. For a preparation or detector error add the corresponding worst-case probability error. The allowed windows were chosen after inspecting the estimates.

## One gap needs a dipole check

For the **three charged stocks**, count their cumulative charge s on the left of each enrolled link. Include the parked −3 in its electric reading, so 108E=Σ(s−3)². Write S=Σs=Σᵢ(449−xᵢ)qᵢ from the terminal positions and charges alone. The sum runs over the three live ranks. With W=445 links and successive separations a,b,

    F = 108E + 7S − 9W = Σs(s+1) = 2a+6b on CCL, 2a+2b on CLC, 6a+2b on LCC.
    Pr(max(a,b) ≥ d) ≤ (⟨F⟩−4)/(2(d−1)),  d > 1.

Both exterior prefixes 0 and −1 contribute zero. Every word costs at least four, and one qualifying gap adds at least 2(d−1). For integer d from 2 through 444 the bound is sharp by mixing touching CLC and CLC with spacings 1,d. Using the whole active price instead of E gives an upper bound. The two-gap proof above does not bound this new mean at late stops.

**Centroid control.** From CLC at (220,221,222) shift the places by 64 times (−2,1,1) or (−1,−1,2), mixing in the ratio 17:11. Each keeps the arithmetic centre and opens one spacing to 193 links. The changes in 108E are −22×64 and +34×64. Their average vanishes. At G the only active edge 45–46 is vacant on all three layouts, so even the total mean price matches. The change in mean S is 384/7 and F rises from 4 to 388. These are supplied endpoint controls. Free production of such an opening remains unproved.

**What extends.** On longer paths at fixed T the [arbitrary-age argument](work_cycle.md#why-the-bound-extends-to-arbitrary-ages) works for each nonzero rational slope β. With L of order log⁷(2+n), take the residual small enough to absorb every polynomial factor above. If the path is too short for the wall estimate it is already too short for the stated separation. This limits complete dilution of any fixed number of odd charges launched with a close pair. It leaves the departure of a bound subgroup open. The [full low-line launches](free_pair_gap.md) have additional active charges and their uppers start among the original ten places, outside the uniform extension across the added vacancies. These estimates do not establish the three physical tags, a rest-energy threshold or the persistence of the two full preparations.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.work_order"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work_cycle" "$m.test_work_order"
~~~
