# Recovering the periodic source with two uncalibrated receivers

**2a · At 18 continuing records, 152 and 153 can determine the ordered score of 291 and both detector gains.** This is the shortest window for the pooled two-way tag rates on unknown four-visit stationary colour inputs. Even two mixtures of the [same five components](../row_26/five_reference.md) give identical rates through 17 with scores more than .00517 apart. Independent calibration [shortens the window](five_signal.md).

## What the two observers compare

Use the [Level 2 chart](../row_26/five_chart.md), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. These are calculated follow-ups with supplied equivalent copies, fixed exterior and aligned release. Number 152–288–291–290–153 from 0 to 4. Start after 23, with 12,01,34,23 repeating. The unprobed preparation repeats after each four visits. The tagged copy need not repeat.

On fresh copies use the [same tag protocol](five_signal.md). Replace the sending end with a ray drawn uniformly from the twelve settings and the receiving end with an independent uniform blank. At one chosen stop the receiver records whether the ray passes. Compare the unconditional rates by sender and stop, counting waits. Each direction has its own fixed affine detector response to the ideal rate, with positive gain. Subtract that direction's measured prearrival rate. This subtracts the offset and the gain times 1/3.

## Why the adjacent rates agree

Write P for the odd-pair projector and T for the registered turn (I + i Swap)/(1 + i). Take R to reverse the five sites and U = R T₁₂ T₃₄. The four unprobed visits act as U² since 01 and 34 commute. Reversal interchanges 12 and 23, so U† P₂₃ U = P₁₂. No physical reversal is required.

**Every four-visit stationary input has equal 12 and 23 rates at this cut.** To see why, exclude opposite eigenvalues of U. Each turn preserves the counts of the three colours. Up to relabelling, the possible counts are 500, 410, 320, 311 and 221. Take one block of each, of sizes 1, 5, 10, 20 and 30. Multiply the characteristic polynomials of (1 + i)² U on them to obtain a monic degree-66 polynomial F over the Gaussian integers. Its roots cover all 243 words. Reduce modulo 13 with i mapped to 5, since 5² ≡ −1. The [exact check](test_five_periodic.py) gives gcd(F(x), F(−x)) = 1 there. Their resultant therefore cannot vanish before reduction. The common nonzero scaling preserves the opposite-pair question.

Squaring now keeps distinct eigenvalues distinct, so U and U² have the same spectral projections. Every preparation preserved by U² is preserved by U. This proves the rate identity, including degenerate eigenspaces. Operationally it even suffices that each adjacent rate recurs at every unprobed period on fresh copies. Averaging over the first n periods preserves both rates, and the finite-dimensional limit drops just the coherences between different eigenvalues of U². A few repeated readings would not establish this hypothesis. The explicit five-component inputs satisfy it by construction.

## Six rate differences suffice

Write Q for the mean of P₁₂ + 2 T₁₂† P₂₃ T₁₂ and a for the alternating probability on 123. Let p be the common adjacent rate, h the 13 rate and x = (1,p,h,Q,a)ᵀ. The upper bound uses only the equality of the adjacent rates.

Take the [centred matrix](five_signal.py) on (sender, stop) in the order

    (4,6), (4,10), (0,11), (4,14), (0,15), (4,18).

Add the two adjacent columns together to get M with five columns. Let D select the rows sent by 0. The measured differences y have entries gₛ(Mx)ᵢ for the corresponding sender s. The [exact calculation](test_five_periodic.py) gives rank five and one dependency vᵀM = 0. With its second entry set to −1,

    v ≈ (−.293625, −1, .350966, .008856, .976339, .005640)ᵀ
    c = vᵀ D M ≈ (.150761, .230092, .051848, .032718, .042906).

Since c has positive entries, cx > .15 for every allowed input. The two scalars vᵀDy and −vᵀ(I−D)y equal g₀cx and g₄cx. Divide each reading by its sender's scalar. Omit the second row and invert the remaining square matrix to get u = x/(cx). Dividing by u₀ gives x, and multiplying each scalar by u₀ gives the corresponding gain.

## Why no earlier stop works

Use x = (64,16,16,40,1)ᵀ/64 and ideal receivers. Restrict M and D to the first five readings, giving N and E. Form a second preparation and two gains by

    w = N⁻¹ E N x,    t = 1/16384,    g = 1 + t w₀,
    z = (x + t w)/g,  g₄ = g,         g₀ = g/(1+t).

Both gains are between .994 and .995. Keep the ideal bit with that probability and otherwise replace it with a blind bit of pass probability 1/3. This realizes the gains while retaining the prearrival rates. Nw = ENx makes the first five differences identical, and the calculation checks every stop in both directions through 17.

| Source | Q | Pass at 18 from 153 to 152 |
|---|---:|---:|
| x | .625000000 | .538769265 |
| z | .619820375 | .536146477 |

For both inputs the [interval calculation](test_five_periodic.py) solves the five weight equations on the same four simple modes and uniform component. All ten exact weights exceed .02. The ordered weights, rounded for comparison, are (.054407, .246404, .423930, .053692, .221567) and (.049716, .041293, .483612, .296113, .129266). The [direct 243-word propagation](five_history.py) uses these mixtures with the common rotations and all twelve tags. From the first six centred rates rounded to 10⁻¹², the predicted seven later differences through 31 agree within 10⁻¹⁰ without recalibration.

## Resolution and scope

If both gains are at least 1/2 and each raw rate including each baseline is known to ε ≤ 10⁻⁶, the error after subtraction in ideal units is at most 4ε. In each direction the absolute dependency coefficients sum to less than 1.33. Its scalar in ideal units therefore has error at most 5.32ε. After dividing and multiplying by the true cx for the error analysis, each entry has error below

    [4 + 5.32 (2/3 + 4ε)/(.15 − 5.32ε)] ε < 28ε.

The inverse rows for normalization and Q have absolute sums below 17 and 63. With 0 ≤ Q ≤ 3, the final Q error is at most (63 + 3 × 17) 28ε/(1 − 17 × 28ε) < 3200ε. This is a deterministic precision requirement. It assumes stable gains and offsets. Extra calibrations, other detectors or known preparation weights change the minimum. The result measures one source score and fixes neither proper elapsed time nor a gravitational response.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_five_periodic"
~~~
