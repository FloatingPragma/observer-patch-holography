# Can a localized charge measure recoil and the stationary phase difference?

**Yes on the seven-holder guide.** After one sweep a lower launched on two adjacent holders has shifted by −.047123 holder spacings on average under a positive ramp. Reversing the relative sign reverses the shift. Four ordinary location frequencies predict a stationary phase difference of π radians per sweep and an inertia of 2 in sweep and two-holder cell units. A separate launch from one holder confirms both predictions with both end guards dark.

The stationary difference compares two branches with the same stock. The inertia is the inverse curvature of the lower branch at zero cell momentum. Neither quantity determines the absolute rest energy of a particle. The localized pulse can spread.

[Experiment](local_force.py) · [Records](local_force.json) · [Independent checks](test_local_force.py) · [Extended-wave comparison](force.md) · [Stationary gap test](shell.md) · [Electric calibration](../threshold_readout/origin.json)

## A localized launch and fixed receivers

Use the [same wiring and balancing exterior](force.py) as the extended-wave test. Number the path 0…6 in this order.

| Index | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Holder | 23 | 20 | 78 | 37 | 39 | 36 | 10 |

One lower moves among six identical colours. A second lower stays at **holder 0 outside the path**. With the moving lower at index j and offset u, the signed outward readings on path links k are u+2 for k < j and u−2 otherwise. Keep the exterior in the receipt and return u units from holder 10 to 23 along the disjoint bypass. The [balance test](test_force.py) checks the incident fluxes on all 80 owners. Use isolated material comparisons, parked spectators and fresh copies at each setting. The geometry comes from the Level 1 run. These launches are simulated follow-ups.

Prepare (|2⟩ + s |3⟩)/√2, s = +1 or −1, including the matching electric writes. The control s = 0 is a fair mixture of the two sharp starts. All three have the same initial locations. No holder records the alternative during flight. At each holder count the next two release records from the agreed launch, including waits. First visit the even links, then the odd ones. The lower starts on the active pair 2–3. It can reach only 1…4 after two counts. Read each holder's local charge at the terminal stop. Neither end can have reflected an amplitude into this result.

| Offset u | Launch | Pr(1) | Pr(2) | Pr(3) | Pr(4) | Mean shift in sites |
|---:|---|---:|---:|---:|---:|---:|
| +1 | plus | .261659 | .261909 | .238330 | .238103 | −.047123 |
| +1 | minus | .238103 | .238330 | .261909 | .261659 | +.047123 |
| +1 | mixture | .249881 | .250119 | .250119 | .249881 | 0 |
| −1 | plus | .238103 | .238330 | .261909 | .261659 | +.047123 |
| +2 | plus | .273012 | .274055 | .226898 | .226034 | −.094044 |
| 0 | plus | .250000 | .250000 | .250000 | .250000 | 0 |

All entries count failures. The same four detectors are used throughout. Phase reversal at fixed ramp and cancellation in the mixture distinguish the effect from a fixed detector offset or a bias in initial location. This short-time displacement depends on the preparation. Dividing the applied impulse by that displacement would give an incorrect branch inertia.

## Recover both coefficients before predicting the other comparisons

Let g multiply I−S in the [registered exchange](../../SPEC.md#the-local-comparison), and χ multiply the squared cut sum in phase units. Advancing one site changes the electric phase price by χ[(u+2)²−(u−2)²] = 8χu. On an active pair remove its scalar term. The traceless generator has diagonal −d,+d and off-diagonal −g where d = 4χu. Its square is ω²I with ω² = g²+d².

With τ = g²(sin ω/ω)² the first contact on the coherent launch gives left and right probabilities 1/2+q and 1/2−q, where q = s d τ/g. At the second contact the two populated sites transfer to different empty alternatives with the same probability τ. Thus

    (P₁,P₂,P₃,P₄) = (τa,(1−τ)a,(1−τ)b,τb),
    a = 1/2+q,   b = 1/2−q,   mean shift = −(1+2τ)q.

Use **only** the positive ramp u = 1 and the plus launch in the first row. Assume the positive first branch 0 < ω < π/2. Then

    τ = P₁+P₄,      q = P₁+P₂−1/2,      h = q/τ,
    g = asin(√[τ(1+h²)]) / √(1+h²),     χ = gh/4.

The result is g = .78539816, χ = .00925926. Agreement with the deposited calibration is checked afterwards. The same model predicts all other rows. Multiplying both rates by (π−ω)/ω gives identical first-row probabilities. The one-count phase below rejects that rival. The [bridge calibration](../local_energy/BRANCH.md#finite-resolution) supports the chosen branch on its declared range. No uniqueness among unbounded rates is assumed.

## A sharp pulse checks the phase without a moving reference

Turn the offset to zero. Fire a sharp lower at 78, then repeat at 37. Use the same four sites 1…4 as the analyser at counts 0, 1 and 2. At each stop on separate copies resolve the normalized directions

    f = (1,1,1,1)/2,        h = (−1,1,−1,1)/2.

With amplitudes x and y along them, the four binary rates are |x|², |y|², |x+y|²/2 and |x−iy|²/2. Subtract the mean of the first two from the last two to recover the real and imaginary parts of x* y. This needs a supplied coherent analyser including the corresponding electric writes. Keep every miss. Divide the complex reading at each stop by its count-zero value. A constant relative analyser phase cancels. Copying the terminal address before this test retains the location probabilities and destroys the two-count interference at the registered rate.

At zero ramp remove the common electric phase. One active pair has diagonal r = exp(−ig) cos g and off-diagonal b = i exp(−ig) sin g. Starting at index 2 the four output amplitudes at count two are

    (rb,r²,br,b²).

The projections give (r+b)²/2 and (r−b)²/2. Starting at index 3 reverses the list, which also reverses the alternating sign at count zero. For either launch the measured ratios at counts 0, 1 and 2 are

    1, exp(−2ig), exp(−4ig).

On the registered law these are **1, −i, −1**. The apparatus is fixed independently of g. The comparison determines a relative phase modulo 2π. Tracking the one-count sign tests its orientation. A changed contact g = π/6 gives the final ratio exp(−2πi/3).

## Why this measures a branch curvature

Group the positions into cells (2j,2j+1). One sweep on the infinite periodic continuation of these two interior matchings has a finite impulse response. The sharp launches at 2 and 3 supply its complete two columns, including both adjacent cells, without either boundary entering. Fourier transform the cell shifts with phase exp(−iK). From the two columns the determinant and trace are

    det U(K) = exp(−4ig),    tr U(K) = 2(r²+b² cos K).

Consequently the lower phase E at multiplier exp(−iE) solves

    cos(E−2g) = cos² g − sin² g cos K,   E(0)=0.

At K = 0 the other phase is 4g on this convention. The two projections above evaluate the zero-momentum sums for the two branches on the finite impulse. The derivative E′(0) is zero and E″(0) = tan(g)/2. Hence in radians, sweeps and cells,

    M = 1/E″(0) = 2 cot g = 2 [P₂/P₄]^(1/4)

where the last rates come only from the sharp index-2 launch at zero ramp. It uses P₂ = cos⁴ g and P₄ = sin⁴ g. This second location measurement yields **2** on the registered law and **2√3** on the changed-contact control. In the [extended-wave test](force.py) the momentum per site is K/2. Differentiating with respect to that variable twice would multiply the curvature by four.

This inference uses the translation law of the periodic continuation. The finite detector records the impulse response and the two relative phases. It does not establish a continuous momentum spectrum on seven holders, persistent localization, a conserved work calibration or a relativistic dispersion. A common cost per unchanged inventory cancels from every rate here.

## Error budget and replay

At absolute error ε per position probability, τ and q each have error at most 2ε. For the positive fit form the ratio interval with opposite endpoints. Bound asin(√[τ(1+h²)]) using the ordered endpoints of τ,h, then divide by the opposite endpoints of √(1+h²). The [receipt](local_force.json) propagates these through χ, M and 4g. At ε = .00001 it gives **1.9999058 < M < 2.0000942** and a gap between 3.1414984 and 3.1416869 radians. Each measured complex projection product has magnitude 1/4 and error at most 2√2 ε given the same budget for each projection probability. Dividing by the launch reading costs at most 2 asin(8√2 ε) < .000227 radians. These are conditional precision requirements including preparation and detector error, with the model, branch and supplied settings held fixed.

Release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Add `--mounted` to the first Python command to check the mounted source.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.local_force"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_local_force" "$p.test_force"
~~~
