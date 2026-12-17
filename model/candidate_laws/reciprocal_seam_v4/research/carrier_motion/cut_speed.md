# Which scalar comparison travels with the guide pilots?

**At 480 pairs the scalar pulse peaks after 683 sweeps. Its signed crossing is at 683.23, against a prediction of 683.30.** Both directions agree at both launch sites. A smooth comparison of the same records over many sweeps has a different range. A pulse delay alone cannot set the directional waits of the scalar field.

[Signs](cut_speed_signs.json) · [Reader](cut_speed.py) · [Receipt](cut_speed.json) · [Spectral check](test_cut_speed.py) · [Finite identities](CutSpeed.lean)

## 2a · Two signs on each of two paths

Use the same two [colour guides](../../openwave/row_28/guide_current.md) as the [modular test](cut_clock.md). Associated launch group 4077605815 comes from the [Level 202 manifest](../../openwave/slice202/receipts/level202-r13952/manifest.json), release `20261203-electric-seams-v1`, run `level202-r13952`, seed 2026120202, SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The sign probabilities are simulated follow-ups. The two paths, compensating exterior, coherent launch, colour phase, common sweep convention and detector settings are supplied.

A and D start at taps 1542 and 1674. At each home launch the even profile E on one path and the difference profile on the other, each in equal superposition with the blank. Each path has 3088 holders. Each sweep takes two continuing records per holder. Read at a shift of d pairs from the home after each of 0 through 770 sweeps on fresh copies. There is no route to an end and back to a reading in that interval. Use both senses at twenty nonzero distances. On the first path choose one of the two taps uniformly. On the second choose one of four uniformly, reversing the sign at either trailing tap. For p and q the X and Y plus probabilities put z=(2p−1)+i(2q−1). The two responses are A=√2 z on the first path and B=2z on the second.

Take W=AB **at equal lags**, precisely the ordered scalar comparison with both receivers translated. Independent responses multiply. The home and short transmissions agree with the previous individual tap readings within 10⁻¹⁴. A 2048-point spectral sum checks both complex responses at every recorded displacement and lag. Reflection and translation are exact for this detector in the bulk. Reversing the lag means conjugating the reverse reading.

### What fixes the pulse speed?

With ω from 0 to π define

    k(ω) = 2 arccos[cos(ω/2) − sin(ω/2)]
    a(ω) = cos(ω/2) / (π √sin ω),      b(ω) = 2 sin ω a(ω).

A and B integrate exp(−inω) cos(dk) against a and b respectively. To obtain this from the [guide resolvent](../../openwave/row_28/guide_current.md), use sin ω=sin²(k/2). The two branches have opposite cosines. The even profile has real expectation 1−sin ω, giving weight cos(ω/2)/[cos(ω/2)+sin(ω/2)] on the indicated branch. Unfold the two branches over 0<k<2π. The Jacobian k′=√(1+1/sin ω) has minimum √2. The difference profile adds the factor 1−cos k.

Write d for the absolute shift. Set g=(√2/8)^(1/3), s=(n−√2 d)/d^(1/3) and P(s)=Ai(−s/g)²/g². For bounded s as d grows,

    d^(2/3) (−1)^n Re W → P(s)
    d       (−1)^n Im W → −P′(s)/2.

At ω=π/2+x, k=π+√2 x+g³x³/3+O(x⁵). Only the positive spatial exponential is stationary. The substitution u=g d^(1/3)x gives the Airy integral. Multiplying both pilots by (−1)^d iⁿ and scaling by d^(1/3) gives limiting real parts Ai(−s/g)/(√2 g) and twice that. For the imaginary part only the odd weights contribute. Both logarithmic derivatives are −1/2 at the centre, giving −1/2 the derivative of each real profile after scaling by d^(2/3). Outside |x|≤R d^(−1/3) near the centre the phase derivative has magnitude at least a constant times d x² for R large. Integration by parts bounds the discarded even and odd terms by O(d^(−1/3)/R²) and O(d^(−2/3)/R). The remaining terms cost O(1/d) in k. Multiplication proves the two limits. This calculation describes the front lobe. First support and a centroid are different timings.

Locate the largest (−1)ⁿ Re W over the full recording, then interpolate the nearest rising zero of (−1)ⁿ Im W. Neither rule uses a distance. The first lobe predicts √2 d + 1.018793 g d^(1/3) from the first negative zero of Ai′. The difference stays below .26 sweeps in 80 transmissions. Inserting the [independent active half echo](cut_flight.json) for √2 d in this formula gives errors below .18 sweeps on all ten arms. The echo alone misses the crossing by .57 to 2.78 sweeps. The [three-stop average](../../openwave/row_28/surface_readout.py) with weights (1,2,1)/4 cancels the leading alternating term. At the 480-pair peak it retains 2.43% of the modulus.

## 2b · Can the same echoes set the smooth field delays?

For a smooth rapidly decreasing lag weight f use the [current comparison](../../openwave/row_28/current_field.md) πN Σₙ W(n) f(n/N). For d/√N tending to ρ its limit is

    ∫₀^∞ p J₀(2ρ√(2p)) f̂(p) dp,       f̂(p)=∫ f(t) exp(−ipt) dt.

For d/N tending to any finite positive speed the limit vanishes. Indeed the frequency density of W is the convolution of a cos(dk) and b cos(dk). At the lower end q=p/N use k(ω)=2√ω+O(ω^(3/2)). Put ω=qu and average the two assignments u and 1−u. After division by q/π the leading integral is

    ∫₀¹ cos(2d√(qu)) cos(2d√(q(1−u))) du / (π√(u(1−u))).

Putting u=sin²θ gives the circular average J₀(2d√(2q)). The phase error is O(d q^(3/2)), vanishing for d=O(N) at fixed p. The average tends to zero for diverging argument. The convolution is uniformly O(q) near zero and O((2π−q)³) at the upper end. Poisson summation gives the stated limit by dominated convergence, with a vanishing upper alias. The frequency sign matters. With f(t)=exp(it−t²/2), d=10 and N=100 the reading is −1.76746. Reversing both Y signs gives −.00368.

**A direct comparison.** Use f(t)=exp(−t²/2), N=64, and D’s observed home response. B and G lie on opposite sides at 64 pairs. Their measured half echoes both give 90.509668 sweeps. Translate f by the half echo in either sense and average, or average the projected delays of that length over a uniform sphere. The respective predictions are −.190834 and +1.348736. The actual translated readings are zero within .0000004. This excludes the direct identification of pilot displacement with these waits. The existing field construction uses separate directional preparations. Its angular delays and proper-time interpretation remain independent premises.

### Why the modular timing shifts

At fixed d the endpoint expansion a cos(dk)=ω^(−1/2)[1−2d²ω+O(ω²)]/π gives

    Im W(n) = −4 d²/(π n³) + O_d(n⁻⁴).

The lower endpoint factors have respective corrections i d²/n and 3i d²/n multiplying their leading terms, whose product is −1/(πn²). This follows by integrating each endpoint power with exponential damping. The upper endpoint powers 1/2 and 3/2 give real mixed terms at order n⁻³.

At B, d=2. The original fixed stops omit unequal tails about each launch coefficient. Fill only the omitted lags through ±770 with −16/(πn³). The 7 to 0 ratio changes from .287546 to .251483. The withheld signs give .251487. With paired lags the odd kernel has zero sum and zero second moment. Its first moment −.986780 cancels in the timing ratio. This recovers the launch centroid exactly, explaining the agreement with the return. The residual discrepancy from the proposed .17645 lies in the finite modular displacement. A common proper light time remains open.

**Resolution.** At 10⁻¹² per sign probability the complex pilot errors are bounded by 4 and 4√2 times that tolerance. Add both errors and their product to bound W. The smallest peak margin exceeds .000037. Dividing the W error by the lower bound on the crossing slope gives timing error below 1.3×10⁻⁸ sweeps. Sum absolute test weights for the smooth errors, adding a Gaussian integral tail beyond 770 using |W|≤1. The delayed predictions have error below .00004 including the active echo calibration and a unit bound on the Gaussian derivative. At fixed modular action and chart, summing absolute moment weights and dividing with the reduced denominator gives ratio errors below .00005. These are required resolutions. The asymptotic errors are assessed separately by finite comparisons. The Lean file checks finite algebra, with the limiting arguments given here.

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/cut_speed_signs.py --rer . --verify
.venv/bin/python -B -m "$m.cut_speed" | cmp - "$d/cut_speed.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_cut_speed.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/CutSpeed.lean")
~~~
