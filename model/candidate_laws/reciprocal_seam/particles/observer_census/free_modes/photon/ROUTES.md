# Can two different launches carry two independent signals along one route?

**On one measured route, every change at both receivers follows from one signed record.** The receivers can tell which loop sent the pulse. A photograph of their readings even gives two independent columns. Comparing their histories shows how different delays can produce those columns with one input. A third receiver on another route breaks that relation.

[Exact comparison](routes.py) · [Records and error bounds](routes.json) · [Source and second loop](DIRECTION.md) · [Three receivers](../../../../openwave/row_29/WAVE_RECEIVERS.md)

## The two sends

Keep release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Repeat the charged circuit on face 67 (A). On a separate copy send the lower weak stock around the disjoint detector loop 75 (B) and restore all stocks. Compare both with the same parked setting. Both launches have three electric thirds in their own oriented circuit and zero initial magnetic difference. The two current columns are independent. After release the bookings stop. These are commissioned trials on the authenticated camera.

Each receiving pair reads opposite electric values across a rim belonging to one active face. Multiply the oriented electric increment by three and subtract its matched blank to read the magnetic contrast. The times below count the pair's own free comparisons after release on the declared c3 schedule. Match by appointment number. No physical speed follows from these counts.

| Face | Receiver offsets, in increasing order | First A | First B |
|---|---|---:|---:|
| 143 | 1557806857 and 1557806862 | 1 | 3 |
| 19 | 1557804578 and 1557804590 | 14 | 16 |
| 30 | 1557804680 and 1557804868 | 8 | 10 |
| 86 | 1557806264 and 1557806267 | 10 | 8 |

At comparison 14, face 19 sees A alone while face 30 responds to B. The determinant of the two simultaneous responses is nonzero. Can the receivers independently vary two responses to the same transmitted rhythm?

## A test that allows for delay

For two sequences define (x ∗ y)[n] = Σ x[k] y[n−k] over k from 0 to n. Each pair sends its reading history to the other. They form

    D[i,j] = A[i] ∗ B[j] − B[i] ∗ A[j].

If both readings are fixed linear time-invariant filters of a single shared input, the filters and the two input histories commute under convolution. Every entry of D vanishes. This tests a necessary consequence of one input. The measured geometry supplies the converse explanation here.

* For 19 and 30, all 33 coefficients through comparison 32 vanish exactly.
* For 30 and 86 the first nonzero coefficient is 2/9¹⁴ at 16. At 32 it is −5.59427 × 10⁻⁶. Even allowing an independent absolute error of 10⁻⁶ in every magnetic contrast, the change is at most 8.988 × 10⁻⁷. The bound sums ε(|x|+|y|)+ε² for each product. For 19 and 30 the corresponding error bound at 32 is 5.509 × 10⁻⁷. This precision test uses the observed signal sizes and an assumed error budget.

## Why the first relation holds at every later comparison

In the 103-face component the seam 1557806862–1557806863 between faces 143 and 140 is the only face adjacency connecting a 44-face side to a 59-face side. The smaller side contains both sends. The larger contains 19 and 30. The experiment checks this independently by graph separation and by the single nonzero entry of the off-diagonal block of K = CᵀC for oriented incidence C. No seam is cut in the experiment.

The free step gives B[n+1] = (2I−K/9)B[n]−B[n−1] in each contrast. Restrict to the 59 faces, with block K₀. Their first two vectors are zero. The entire external contribution to the next vector is

    −e₁₄₀ K[140,143] B₁₄₃[n] / 9.

Consequently the measured history of pair 143 determines every later reading there by induction, including any radiation returning across that seam. The code takes this one recorded input from the Collider and predicts the 128 comparisons at 19 and 30 for A and B exactly. A separate recurrence checks all 443 active seam increments on both trials. The JSON stores contrast n multiplied by 9ⁿ.

Thus the transfer from the two launches to receivers wholly beyond this boundary has rank at most one over rational functions of delay. Every regular frequency response on that route factors through the same scalar. For the [ideal quantum calibration](QUANTUM.md), these are the calibrated displacement responses on matched arms. No assumption about an unseen polarization follows from the conditional count. The proof concerns linear electric and magnetic responses on this aperture with no independent input on the far side. It neither restricts time coding of other data nor excludes a second response in a wider reconstruction. The nonzero control uses different paths. Establishing transverse polarizations requires a common measured momentum and direction as well as independent responses.

Run `python3 -B routes.py` in the [camera environment](QUANTUM.md#joint-simulation-and-verification). The output should reproduce `routes.json`.
