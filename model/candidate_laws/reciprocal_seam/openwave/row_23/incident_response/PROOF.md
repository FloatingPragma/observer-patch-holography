# A terminal price from two opposite charge histories

The [source plan](DESIGN.md) uses the Level 1 service at 1–3. Its [pinned chart and strict-column checks](../pair_response/measure.py) match the archive and the Collider. The [acquisition](acquire.py) uses a 24-dimensional number basis for the selected oscillator. The [separate tests](test_response.py) repeat with dimension 32 and check exact oscillator characteristic functions. This is a calculation on one registered construction with additional apparatus.

## The actual electric comparison

Use outward current from the smaller owner. With a double at 1 and a vacancy at 3, place colours at 0, 4 and 5, vacancy at 18 and neutral single stocks elsewhere. The common longitudinal field is the minimum-square solution for those charges. Set the transverse ground as in c5 and add the specified incident preparation. The moved word shifts the seam 1→3 by D = +3 electric thirds. Occupied addresses stay fixed between apparatus contacts. The c1 echo J swaps the blank with the full strict column, holding its orthogonal complement fixed. In its symmetric private coin the two occupied amplitudes are equal after absorbing their relative minus in the basis. Preserve the four actual terms when acquiring outcomes.

Let I and J' be the two moved indicators during the windows, and L the final moved indicator. Sharp readings in order on matched copies give 3,1,3,1 eighths at 00,01,10,11. The intermediate test asks only for the moved bit. It leaves blank and unmoved indistinguishable. The frequency of switching is 1/2. On the unmarked copies the four histories ending moved have amplitudes proportional to (1,−1,3,1)/√32 before phases, by two applications of J. Allowing both private coins gives the same probabilities. See the [bridge derivation](../crossed_price/PROOF.md#the-switching-histories).

Transposing 0 and 18 makes the five dressed full exchanges on 0–3–1–18 and back, omitting the final edge of the forward path in the return sequence. It restores both intervening holders for every blank and occupied term. The net shift v on 0→3, 1→3, 1→18 is (−1,+1,−1) electric thirds. The observed payment is

~~~text
W = ⟨2v·E + v·v⟩ / 18.
~~~

Even on a fluctuating field this difference depends only on first moments. The translation commutes with these sharp readings up to its fixed shift. In the basis removing the final charge translation, write E = E_res + L D. The contribution of L is P(L)/3. At the terminal echo E_res commutes with the matter operation in that basis. Tracing final matter removes all off-diagonals in the second word from its expectation. Averaging the four common masks exp(−imπ/2) on each moved word then removes off-diagonals in the first word. Thus only for this residual part one may sum the sharp histories directly. Writing S for the free update on electric and magnetic components and taking the electric part at the end gives the residual displacement

~~~text
I (S^(2N) − S^N)D + J' (S^N − 1)D.
~~~

For one window it is I(S^N−1)D. These expressions follow by adding D at formation, changing it by (J'−I)D at the first echo and removing J'D at the second. Ground, a single number excitation and the equal four coherent phases each have zero incident mean. This proves cancellation of the common residual in the **payment contrasts**. No assumption that the access bonds are bridges enters.

For P(L) the common mask average keeps only equal I+J' totals. The surviving distinct histories are 10 and 01. Recording J' eliminates that interference. The difference of marked and unmarked payments is therefore the real part of their normalized overlap times 1/16. Add a quarter turn on the second moved bit for the other quadrature. In the single-window comparison take price differences between opposite phases. Dividing each complex contrast by its own ground value removes the ground overlap, static phases and common scale. Both quadratures are essential when the ground overlap carries a phase.

## Why the half point moves

For one incident line write k² for the measured sum of squared face curls weighted by inverse area divided by the squared electric norm. The centered calibration sets initial magnetic B = A⁻¹ CᵀE / 6. The free step gives the next electric projection c = cos φ = 1−k²/18. The field bound [CᵀC ≤ 9 A](../../../SPEC.md#electric-seams) gives 0 ≤ k ≤ 3. There is no assertion that these chart units and the bond ruler are calibrated to the same continuum length. The numerical kR comparison grants that proposed identification. It fails even on this convention.

On a single mode the initial electric quadrature at the source evolves as Xₜ₊₂ = 2c Xₜ₊₁ − Xₜ. Define U as the sum over the first N records and Y as U minus the next N-record sum. The independent [moment bank](moments.json), added after the main scan to check the variance hypothesis, gives the excess second moments s₀, s₁, s₂ above ground. The symmetrized cross moment of X₀,X₁ above ground is

~~~text
(s₀ + 4c²s₁ − s₂)/(4c).
~~~

Propagate the linear recurrence for coefficients only. It gives both powers V(U) and V(Y) from these three measurable inputs. This step requires a single isolated mode. The measurements are on separate copies. They imply no simultaneous sharp values of noncommuting quadratures.

The [commutation through a charge word](../pair_response/INCIDENT.md#exact-small-signal-prediction) gives a phase gXₜ at each moved step on a coherently displaced input. Here g = 3h/κ is calibrated independently. For a general incident mode the relative unitary of two histories is a Weyl displacement times a scalar, because the field evolves linearly and the displacement commutators are scalars. The scalar cancels against the ground comparison. The two comparisons therefore sample the ground-normalized characteristic function at gU and gY respectively. In the number-one oscillator a quadrature is distributed as its ground Gaussian weighted by its squared standardized value. Twice differentiating the Gaussian characteristic function gives exactly

~~~text
1 − contrast₁/contrast_ground = g² V / 2
~~~

for either quadrature, since its excess second moment is twice its ground variance. No fit to either price is made. The acquisition instead sums coherent histories of the other 25 modes and propagates the selected oscillator by explicit number-basis matrices. Its vacuum and excited states are supplied comparison inputs.

The occupied line is rotationally symmetric in its calibrated oscillator coordinates. The two interval sums differ by a rotation Nφ. Thus the ratio of losses is V(Y)/V(U) = 2−2cos(Nφ). For N=1 this grows to 1 on the full band and reaches half at k=3/√2. For N=4 the maximum is 4 at φ=π/4. Its first half is φ=π/8, hence k=6 sin(π/16). The same width predicts neither change on its own. An independent check dilutes each one-quantum preparation with the ground at weight min V(Y)/V(Y) for that bank. Equal difference power then gives equal induced loss by linearity, in spite of unequal k.

## Which classical waves are excluded

Consider any probability mixture of coherent displacements on the same line, independent of the target. Retain a common ground field, apparatus and charge action. Each displacement contributes the same overlap multiplied by a phase exp(i g y), where y is its classical difference of the two electric sums. The excess power above ground measures E[y²]. The real part of the complex price ratio is E[cos(gy)].

For t ≥ 0 use f(t) = cos √t up to π² and −1 thereafter. This lower bound on cos √t is convex. For x = √t between zero and π, the second derivative has the sign of sin x − x cos x, which starts at zero and has derivative x sin x ≥ 0. At π² the first derivative joins zero continuously. Jensen's inequality yields

~~~text
Re(contrast/contrast_ground) ≥ cos(g √V(Y))    for g √V(Y) ≤ π.
~~~

No amplitude cutoff or symmetry of the mixture is needed. The fourth line in the four-record bank gives V(Y) = 36.91687963. The observed ratio 0.94302951 lies below the bound 0.94356840. An ordinary random wave with equal power would need at least 37.2728 of total difference power to reach that ratio. A preparation with additional unmonitored modes, unknown gain or a correlated apparatus requires separate calibration. This rules out the stated displacements, without identifying every possible quantum preparation.

## Receipt and resolution

Prices and powers are rounded expectations in units of 10⁻¹⁴. In [prices.json](prices.json) each mode gives norm square, area-weighted curl square, first projection, signed local mode amplitude and ground, single-quantum and random electric powers at launch. Rows are ordered by increasing line index from zero. A price bank contains the three preparations in that order. Each array holds four one-echo prices at quarter turns 0 through 3, then the two common-mask means for the unmarked and marked two-echo comparisons respectively. The latter means use relative turns 0 and 1. In the moment bank the inner order is the same three preparations, at each of the three waits.

Both ground reference magnitudes exceed .05. Even 10⁻¹² absolute error per price contributes under 2 × 10⁻¹⁰ in a complex ratio by the triangle inequality. The independent bound on g is ±1.08 × 10⁻⁸. On line 3 the [test](test_response.py) increases that gain to its upper limit and grants 10⁻⁶ extra difference power. The remaining separation exceeds .000538. This power allowance comfortably covers arithmetic rounding. At the measured c, the two recurrence coefficients stay below 2 in magnitude up to record 7, so their sums are below 16. With 10⁻¹² per power reading, propagation of moment errors contributes less than 10⁻⁸ in V(Y). Through seven steps the derivatives of both coefficients with respect to c have magnitude below 32 in the 10⁻¹² neighbourhood of this reading. These are tolerances for the deterministic calculation. No physical sampling precision is claimed.
