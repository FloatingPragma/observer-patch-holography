# Three stopped patterns in one charged inventory

**The two measured gaps are 1.287002 and .567588 radians per sweep, modulo a turn.** Their difference contradicts the equal spacing required by the three kinetic curvatures for common relativistic motion. Even without the repeating-guide interpretation, a separate order bit bounds the spectral spread on the ten actual holders.

[All rates](rest_fringe.json) · [Calculation](rest_fringe.py) · [Integer checks](test_rest_fringe.py) · [Earlier kinetic test](../calibration/INERTIA.md)

## 2a · Same letters and clock

Use the [Level 4 contacts](../row_30/waves.json) below, numbered from zero, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Wiring and priorities are archived. These readings are simulated follow-ups.

    (1207,1204) (1192,1236) (1239,1238) (1244,1247) (1245,1237)

A sweep is two continuing writes on each local clock, waits included. The registered visits act within the displayed cells then between cells. Supply matching, coherent launches including their electric writes, aligned colour detectors and fresh copies. Put one 5, one 2 and one 3 among seven 1s. For 5 at i set rightward flux +2 in thirds before i and −2 thereafter. Park a lower at each of holders 1 and 2 outside this list. The receipt gives the common balancing exterior. The [contact law](../../SPEC.md#the-local-comparison) charges 36/108 for the electric sum on every word at each visit. After dropping that common phase each active edge applies (I+iS)/(1+i).

Use n = 1, 2, 3. Take the first n letters of (5,2,3) and assign their sorted positions the [ordered amplitude](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites) at t=1/2. Use equal amplitude for all orders and for every placement of the remaining letters. Normalize on the ten holders. Thus even a one-letter wave has both companions moving on the guide. This embedding intertwines every exchange. Swapping two selected or two unselected letters preserves the amplitude. A mixed swap moves precisely the selected position, and the same rule holds for its electric write. No parked companion phase or extra inventory price distinguishes these arms.

Compare successive preparations a,b. At each of zero, two and four writes, record positions on separate trials launching (a+zb)/√N with z = 1,i,−1,−i and N the corresponding squared norm. Keep every trial. For any event P with frequency p form

    C_j = Σ conjugate(z) N p /4 = ⟨Uʲa | P | Uʲb⟩,

where j counts sweeps. At holders 1239,1238,1244 ask for 5,2,3 respectively. Read arg(C₁/C₀). Hold out all four probabilities at write four. Use C₂ = C₁²/C₀ and the launch mean of Np to predict Np at two sweeps as that mean plus 2 Re(z C₂). The four forecasts agree within 10⁻¹² in the replay. At z=i they give .00074252 and .00105698. Incoherent equal mixtures give .00355159 and .00996825. A retained arm label requires the mixture weights, with no interference.

## 1 · An unconditional finite bound from the same trials

Now ask whether 5 comes before the additional selected letter (2 then 3). This uses all positions, including both walls. For this P, d = |C₁−C₀| is .272321 and .146955. With absolute error ε = 10⁻⁵ per probability and exact norms, C costs at most 2ε since the four N sum to eight. Subtract 4ε from d. The following lower bounds in radians per sweep include that allowance.

| Comparison | RMS difference | Largest separation across the two supports |
|---|---:|---:|
| 1 to 2 | .385 | .546 |
| 2 to 3 | .207 | .294 |

Take independent spectral draws of the sweep U on a and b. Let δ denote their angular difference. Use the sign 2P−I since the total overlap is conserved. Its change has magnitude 2d and is bounded by the trace norm of

    |Ub⟩⟨Ua| − |b⟩⟨a|.

This rank-at-most-two norm is at most √2 times the Hilbert–Schmidt norm, whose square is 2 E[1−cos δ]. Hence RMS δ ≥ √2 d, also for every real logarithm assignment. The bound does not require either launch to be a single line.

Let Δ be the largest shortest circular separation between the two supports. If Δ < π/2, lift one b phase to zero, lift a phases within Δ of zero and b phases within Δ of a fixed lifted a phase. Every cross difference is at most 3Δ < 2π−Δ, hence at most Δ in absolute value. Choose a centre between the midpoints of the two enclosing intervals. Their radii about this common centre obey α+β=Δ. Replacing U on each input by this same scalar phase gives 2d ≤ 2 sin(α/2)+2 sin(β/2) ≤ 4 sin(Δ/4). Thus Δ ≥ 4 asin(d/2) here, also immediate if Δ ≥ π/2. This concerns spectral support, without identifying an isolated line or a minimum spacing.

## 2b · What the local gaps would weigh

The relative [compact branch](../calibration/INERTIA.md) has cell pitch K and sweep phase exp(−iΩₙ), with

    Ωₙ(K) = 2 atan(1/n) + 2 asin(cos(K/2)/√(n²+1)).

The stationary setting has K=0 and zero group velocity. It is a band maximum. The identification assumes the repeating interior and the supplied wave family. No normalizable infinite centre plane wave or finite-box eigenstate is needed for the detector prediction. All predecessors of the three central addresses through four writes fit on the ten sites. The spectator identity thus gives C₁/C₀ = exp(i(Ωₙ−Ωₙ₊₁)) and the held formula exactly.

Suppose these phases have a common zero and a common conversion to energies √(Mₙ²+h(K)), with positive rest readings, h(0)=0 and the same smooth squared momentum function including speed units. Absorb the common scale into M and h. Even allowing reversed phase orientation, Ωₙ″(0)=−1/(2n) forces Mₙ proportional to n. The gaps must agree modulo a turn, for **every** choice of integer lifts. Instead their difference is .719414, above .70 with the rate allowance. Each angle error is at most 2 asin(2ε/min(|C₀|,|C₁|)). This test uses the derived curvature, not an estimate of a derivative from two settings.

**Finite moving control.** Compare each stationary arm with its own K=±1 input. Set d=tan(K/2) and t=1/2−(n²+1)d/[2(n+√(n²+(n²+1)d²))]. At launch the same event shifted one cell right gives the relative pitch from its C divided by the original C. Both pitch signs give sweep differences xₙ of .231922, .120671, .081086. Use the short increments and rest gaps in the orientation that makes the moving energy increases positive. For adjacent x>y with positive rest gap g the required value is

    h(1) = (2g+y−x)/(1/y−1/x).

Even using the full angle allowances, the first pair requires above .466 and the second below .367 at the same pitch. The tests repeat this at −1 and recover .64 on a planted common input. This finite check assumes the indicated lifts. The curvature contradiction does not.

## 2b · Hold out the third moving arm with three independent energy zeros

Allow Ωₙ(K)=Bₙ−√(Mₙ²+h(K)) with arbitrary constants Bₙ. Keep the derived rest curvatures, one clock, positive masses, the same smooth h with h(0)=h′(0)=0 and short phase increments. Then Mₙ=nM as before. Compare each arm **only with itself** between rest and the same supplied pitch. Use the central frequencies at writes zero and two. The positive increments x,y,z for n=1,2,3 cancel every Bₙ. At either sign of K the first two predict the third without knowing h,

    x²+2Mx = y²+4My = h(K),
    M = (x²−y²)/(2(2y−x)),     z = √(9M²+y²+4My)−3M.

On x>y>x/2, M increases with x and decreases with y. At fixed y the predicted z decreases with M since (z+3M)∂z/∂M=2y−3z<0. Indeed n xₙ=h/(√(M²+h/n²)+M) increases with n. At fixed M, z increases with y. Thus opposite corners of the x,y error box suffice.

Use **.00025 radian per increment** including preparation uncertainties. With exact norms and programmed pitches, 4×10⁻⁸ absolute error per rate suffices by the angle bound above, since every moving contrast exceeds .00075. This is a tighter resolution requirement than the first test. These are simulated frequencies, with no claim about sample size. If pitch matching is approximate the allowance must cover its effect too.

| Absolute cell pitch | Required M from x,y | Predicted z | Held z including error |
|---|---:|---:|---:|
| 1 | 1.9199–2.2725 | .080864–.081310 | .080835–.081337 |
| 3 | 2.7421–2.7628 | .599193–.599717 | .598509–.599010 |

Both pitch signs give disjoint M ranges. Even at pitch 3 alone, the third reading misses by over .00018 after errors. At pitch 1 alone the held intervals overlap, though tightening to 10⁻⁷ radian per increment would separate them. A synthetic control with M=1.7, h=K²+K⁴/20 and three unequal offsets passes both checks. This probes a similar hypothesis to the [current ratio](../rest_reference/inertia_ratio.md) on different inventory and clocks. Neither test calibrates the other's scale.

These are collective comparisons on selected preparations. The interpretation could fail through companion dynamics, a different dispersion or distinct momentum conventions. Neither a charge-independent creation price nor an identification with proton or neutron, a physical time standard or absolute masses in MeV follows.

Run from RER with

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -m "$m.rest_fringe"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_rest_fringe"
~~~
