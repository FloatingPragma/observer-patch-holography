# What do the two ends of a Level 202 transfer measure?

**Each end separately measures the same distance. Four positions require three Euclidean coordinates, even at fixed separation of two tags.** The rank-three slow band makes the comparison possible. How much space the observers explore is a different question. Every surveyed holder lies on one of two parallel planes.

[Spacetime paper, N.8](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=125) · [Finite identities](Ends.lean) · [Two observers' readings](endchecks.json) · [Independent controls](test_ends.py) · [Journal predictions](ROUTES.md)

[Extent across many stops](DESTINATIONS.md) applies the separate ranges to two booked signals. Four reference pairs give the position and predict the range to a fifth.

## 2a · Which readings can a holder make?

The [five holders](fan.json) are on release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202. The run manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. [Extraction](fan.py) checks the home and settled loads, all offers including the reverse votes and observer 0's first receipts against the [survey](slice.json).

| Holder | Offset | First report at observer 0 | Load at home and settled | Prepared single |
|---|---:|---:|---:|---|
| O | 1597158950 | 59 | 1 | colour |
| A | 1597158951 | 58 | 1 | colour |
| B | 1597158956 | 60 | 1 | weak upper |
| C | 1597160473 | 60 | 1 | colour |
| D | 1597160475 | 61 | 1 | weak lower |

O is the local junction. Observer 0 is the distinct receiver 1597151118. The four enrolled arrows CO, BO, AO, CD have port pairs (10,8), (1,2), (3,0), (1,2) and priorities 7, 9, 10, 17. All exits are at A. Cutting any arrow separates its two parts. The [control](test_ends.py) changes a reverse offer to open an extra exit. The archive check then fails.

**Fresh release.** Supply the labels above on copies of these five singles, identical colour polarizations and a zero exterior. The charges in thirds are +1, 0 and −3 for a colour, upper and lower respectively. The initial electric reports on the arrows are −2, 0, 1, 3. Visit CO, then BO and CD together, then AO, twice through this order. Each observer counts continuing local writes from release, including waits. Matching those writes is part of the protocol. These six counts give no conversion between modular duration, observer 0's receipt indices and laboratory seconds.

A reads the five local classifications. O receives the opposite electric reports and reverses their signs. If the tail side has size m and contains the upper and lower with indicators u and v, its outward report is F = m − u − 4v. For m = 2, 1, 1, 4, the remainder and quotient of m − F on division by four give both indicators. The four cuts locate both tags. Neither observer needs the other's position estimate.

The [terminal trials](ends.json) first support all twenty ordered placements at write six. The counts from release are 1, 1, 4, 6, 10, 16, 20. The smallest probability is .000419837938798. [Replay](ends.py) compares the independent two-site calculation with the full exchange and with bounded integer arithmetic using [eight factors](support.py). Splitting each simultaneous pair is exact since the two factors commute with CD's price assigned to CD. The degree twenty Taylor sum and rounding at each factor give an error below 3 × 10⁻¹² per probability. The six permutations of the three colours reproduce the reduced calculation on the symmetric product in every layer. For a control, record both tag sites at each visit. The probability of the lower at C falls from .662858 to .374998. We infer displacements between sightings and leave the intervening paths unresolved.

## 2b · What distance do the two teams agree on?

The first team uses ports 3, 1, 10 and the second uses 0, 2, 8. For each of twelve polarized colour preparations, read the pass frequency at each of the six filters conditional on the terminal report. Use the first remaining colour in the order O,A,B,C,D. Subtract the result of the opposite preparation. With the common colour product these tests use the same exchange probabilities. Add the signed responses along a route, reversing the outward sign on the second team. Reversing a crossing reverses both teams' contributions. Each team sums the squares of its twelve totals and divides by four.

The [pilot calibration](network.py) uses [local reports](stationary.json.gz) with settings 0, 1, 4 at A and 5, 8, 9 at O. For the matrix N of twelve unit directions the signed response matrix is NNᵀ = 4Π₃, where Π₃ projects onto the carrier's three slow modes. Thus NᵀN = 4I on those modes. The measured sum of squares gives the displacement norm without supplying a position. This is where the rank of the band enters. Which combinations are actually sampled depends on the contacts.

Call the three directed unit responses U,V,W. The teams use (n₃,n₁,n₁₀) and (−n₀,−n₂,−n₈). In each Gram matrix the diagonal is one and every other entry is −c with c = 1/√5. For signed crossing counts i,j,k the squared distance is

    D² = (1+c)(i²+j²+k²) − c(i+j+k)².
    det Gram = (1+c)²(1−2c) > 0.

In the polarization frames established at the shared station, the first two directions agree. The third requires a reflection fixing their span. Composing that reflection with the pilot map gives the spatial isometry Q. The polarization continues through its original exchange. The shared report of A fixes the translation t. For row vectors the records give x_O = x_A Q + t. With O as origin the five positions are 0, −U, −V, −W, V−W. Unit bearings follow by normalizing differences. For each tag, divide its change from launch by six matched local writes. These mean velocities obey v_O = v_A Q. The maximum numerical disagreement in positions, relative displacements and velocities is below 10⁻¹¹. [All twenty comparisons](endchecks.json) include both ends' squared distances.

Hold the lower at D at the stop. The upper can arrive at O,A,C. Hold the upper at B instead and the lower can arrive at O,A,C. Each triple of displacements has the positive Gram determinant above. Even a change of size cannot account for the following four reports.

| Upper and lower | Probability at write six | Separation |
|---|---:|---:|
| A B | .07804430 | √(2+2c) |
| A C | .43295792 | √(2+2c) |
| B C | .16782502 | √(2+2c) |
| O D | .00041984 | √(2+2c) |

The centres have three differences from the first with absolute determinant √(det Gram)/4 ≈ .117557. These are alternative terminal reports from the same release. No trajectory joining the four is assumed.

**Instrument control.** On the oblique pair (10,8) the [mean signed response](ALIGNED.md) has squared length (1+c)/2 ≈ .723607. Each end measures one. Averaging before squaring discards one quarter of the squared difference. Among isotropic, end-symmetric quadratic rules b(‖L‖²+‖R‖²)+2k L·R, matching the two unit calibrations requires 2b+2k = 2b+2kc = 1. Thus b = 1/2 and k = 0. The two separate ranges already agree here. Uniqueness is restricted to that class.

**Resolution.** At fixed calibration suppose each joint probability and conditioning probability has absolute error at most ε = 10⁻⁸. Each signed response changes by at most δ = 3ε/(.000419−ε). With at most three links the length error e ≤ 3√12 δ/2 < .00038. All distances are below 2.61. Polarization of the squared distances bounds the spectral error of each three-by-three Gram matrix by 4.5e(5.22+e) < .009. Both smallest eigenvalues exceed .028 on the tested tetrahedra. This is a tolerance calculation for a detector, separate from the arithmetic guarantee on the simulated probabilities.

**Could a plane also fit noisy reports?** The [distance-only check](test_ends.py) uses the ten squared ranges R at each end, in both orders. Write each midpoint as weights of 1/2 on its two sites and subtract the AC weights from AB, BC and OD to form the rows of S. They sum to zero. Thus the Gram matrix of the three centre differences is −SRSᵀ/2, with no fitted positions. For a = (1+c)/2 its rows are (a,a/2,−a/2), (a/2,a,0), (−a/2,0,1−a). Bracketing a between .72360679 and .72360680 leaves all leading minors positive after subtracting .022 I. If a rival also fits within .00038 per length, each squared range may differ from the ideal by at most .00076(5.22+.00076). The sums of absolute coefficients in the rows of S are 1, 1, 2. Half the sum of their squares is three, bounding the Gram perturbation in operator norm by three times the range-square error, below .012. The remaining positive margin excludes any planar Euclidean fit of these midpoints. It permits a planar model with an additional two-valued variable affecting its distances.

## How far can observers go?

[All 17,320,260 enrolled contacts](ALIGNED.md) in the prefix alternate teams. From observer 0 the signed sum h = i+j+k is zero or one. The two other integer coordinates return unchanged around every surveyed circuit. Together they fix all three counts. The projection onto the unit normal along U+V+W is hH with H = √((1−2c)/3) ≈ .18759247. A separate fixed polarizer along this sum on each team reads H times the difference of the two site types for all twenty terminal reports.

Two different sites of one type have spacing at least L = √(2+2c). Packing disjoint disks of radius L/2 on each plane bounds the number in a ball of radius R by 2(1+2R/L)². A planar address and a binary label encode the entire survey. This gives a three-dimensional Euclidean distance on the measured sites with bounded thickness. A third extended direction would require further readings that escape this bound. [The receipt test](ROUTES.md) also explains why the journal alone cannot select between the two range conventions.

## Control on the Level 4 folded guide

The [gravity comparison](../../openwave/row_27/folded_guide.md) uses 288–291–290–481–483–480 on the same release, seed 2026120113, Level 4 manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. [Checking the five contacts](test_ends.py) gives pairs (1,2), (1,2), (0,3), (2,1), (2,0). Here put U = n₁, V = n₀, so U·V = c. Alternating the holders gives steps (U,U), (U,U), (V,V), (−U,−U), (−U,−V). The last step has inner product −1 with the first on one team and −c on the other. No common end isometry exists for these readings.

For 288→480 and 480→483 the two reports are respectively (V,U) and (U,V). Their averages coincide. The joint comparison obtained by dividing each ordered pair by √2 gives two unit lengths with cosine c and rank three over the five steps. That joint instrument needs both records. The first signals still take five and one writes. The cycle 576–2368–4992–1280–384–576 even precludes a global division into alternating teams on this component. This control supplies no common gravity calibration.

## Replay

From the research repository root, run the first command with the release mounted. The other checks use the bounded files here. The [independent receipt](ends.json) binds [the five-holder input](fan.json) by SHA-256 `ab2d7dc10e8864485997dff96aeaf62952e52e6a6dba6b8bb2d0e852038c0fd5`.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.fan" --verify
.venv/bin/python -B -m "$m.ends"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$m.test_ends"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/Ends.lean)
```
