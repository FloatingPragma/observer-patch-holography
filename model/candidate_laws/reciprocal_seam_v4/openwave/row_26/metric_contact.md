# Can a change of exposure measure local energy and pressure separately?

**Four visits suffice at 481 if some contacts can shorten as others lengthen. Even an unlimited sequence of increases fails a directional test.** On one preparation every active contact has a smaller mean generator, yet the reading in one direction is larger. This concerns a first variation of the ordered matter action.

[Measured rates](metric_contact.json) · [Replay](metric_contact.py) · [Operator and interval checks](test_metric_contact.py) · [Local tensor](stress_balance.md) · [Independent receivers](contact_tensor.md)

## 2a · A local action derivative

Use the same simulated [Level 4 release](shared_relays.md) on 291–290–481–483–480, fixed exterior and three equal-charge colours. Release `20261203-electric-seams-v1`, seed 2026120113 and manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6` fix the wiring. The participants count continuing records including waits. A visits links 1 and 3, B visits 2 and 4, numbered from the left. Subtract the common electric contribution.

Write P for a link's odd projector, T = exp(−iπP/2) for its turn. At 481 just before A define

    d = P₃,        x = T₃† P₂ T₃,       y = T₁† P₂ T₁.
    E = d+x+y,     F = y−x,             S = x+y−d.

These are the energy, rightward flux and pressure from [local balance](stress_balance.md). Compare the negative matter phase derivative iU†∂U in radians. For trial fractional changes f in time and g in length and a cross term w, test the longitudinal coupling

    (π/8)(fE−gS−2wF)
      = (π/8)[(f+g)d + (f−g+2w)x + (f−g−2w)y].

In a local frame this sign corresponds to δg₀₀ = −2f, δg₁₁ = 2g, δg₀₁ = 2w and minus the variation of the matter action. The equal change f=g=1, w=0 gives πd/4, exactly half the active contact derivative. It fixes the scale **if** this is the metric trace. A pure time variation needs both orders of comparison with the idle link. A pure spatial variation enters with opposite signs on that link and the active one.

Here are two ways to realize the derivative mathematically.

* **Existing visits only.** At offset t let oₜ,iₜ be the active outer and inner odd rates measured by the [four-basis repeats](live_source.md), p = 3−4 Pr(repeat). [Transport](source_transport.md#five-visits-suffice-on-every-input) gives the two adjacent centre readings

      q  = −o₀+i₀+i₁+2o₂,       q′ = −o₁+i₁+i₂+2o₃.
      E = (q+q′)/2,              F = (q′−q)/2,       S = E−2i₀.

  Divide each resulting coefficient of the desired score fE−gS−2wF by four. Change the corresponding exposure from one to one plus λ times that coefficient. The product rule gives the proposed derivative at zero. The [checks](test_metric_contact.py) verify these linear identities on all 243 colour columns. The eight active effects are already independent on the single-marker space. Thus these four-visit weights are unique, and the pure time or pure length reading needs the fourth visit in this linear class from A.
* **Two orders within A.** Form the mean of two first variations with the same unperturbed A. Turn 3 before 1 on one copy and 1 before 3 on another. Insert a trial turn on link 2 between them, with exposure λ(f−g+2w)/2 in the first order and λ(f−g−2w)/2 in the second. In both change the exposure of 3 by λ(f+g)/4. Pulling the insertions back through the earlier turn gives precisely x and y. This uses the same generator but introduces an idle-link variation. Neither a fractional pulse nor a change to the law is needed to **read** its predicted slope.

## An all-delay control

For a directional setting v use (f,g,w) = (1,−v²,v)/(1−v²). At v=3/5 the score is d+4x+y/4. Both ordered insertions above have positive exposure slopes. Could any nonnegative changes confined to active contacts give this response?

Supply four instances of colour 1 and one of colour 2. Use the five possible addresses of colour 2 as basis. Let u be the uniform unit vector. Choose unit modes h,k of BA with the first coordinate real and positive. Their multipliers are respectively −√(1−a²)−ia and √(1−b²)−ib, where a=(5−√5)/8 and b=(5+√5)/8. Compare the unlabelled mixture of h,k with weights 2/5,3/5 to the coherent launch

    (h + (−12+5i)k/13 + √2 u)/2.

The uniform contribution has zero odd amplitude everywhere. At any active link let H,K be the two modal odd rates. They repeat every sweep. By the triangle inequality the coherent rate there is at most (√H+√K)²/4. Subtract this ceiling from the mixture's (2H+3K)/5.

| Active links | H | K | Mixture exceeds ceiling by |
|---|---:|---:|---:|
| 1,4 | .23458273 | .28078875 | >.005139 |
| 2,3 | .61414555 | .10725176 | >.001335 |

The [interval test](test_metric_contact.py) checks both visits using the roots of the exact characteristic polynomial (λ−1)(λ²+2iaλ−1)(λ²+2ibλ−1). It reconstructs each mode from the first four rows of A h = λ B† h before normalization. Thus at **every** visit every active derivative is smaller on the coherent trial. Any common nonnegative weighted sum, even over arbitrarily many undisturbed visits, preserves this order. A preparation-independent offset cancels.

On fresh copies use the [three receiver settings](contact_tensor.md) in slots 4,5,3. Pulse 483 and read 481 at one count. Then in separate trials tag 291 or 483 and read 481 or 290 respectively at two counts. If the three averaged hits are D,X,Y then d=4(5/12−D), x=4(X−5/12), y=4(Y−5/12). All trials count. The complete local colour tables independently reproduce the three signs through their entropy derivatives at the [correlated reference](contact_clock.md).

| Preparation | D | X | Y | v=3/5 | v=0 | v=−3/5 |
|---|---:|---:|---:|---:|---:|---:|
| Mixture | .339164 | .488206 | .488206 | 1.526180 | .882325 | 1.526180 |
| Coherent | .342479 | .490718 | .473771 | **1.538671** | .821371 | 1.284472 |
| Same mode weights, phases erased | .371579 | .455316 | .455316 | .837383 | .489542 | .837383 |

The first directional difference exceeds .0124909. Errors of .00001 per hit cost at most .00042 in this difference. At that same precision on each modal repeat the all-delay margin stays above .0012, conditional on the specified modes and launch. The calculation supplies exact preparations and numerical expectations. It specifies required resolution without assuming experimental access to exact modes.

## 2b · Interpretation

At the [stationary pressure match](stationary_pair.md), δo=0 gives δE=2δi, δS=δF=0 at the centre. The replay includes the [low inner launch](low_inner.md) and the high coherent launch ψ. At 481 both give S=1/3 and F=0 within 10⁻⁹ while E rises from .525258 to 1.666667. Separating length and time this way retains the [blank calibration test](blank_gain.md).

The new reversal concerns a coherent direction away from that family. It excludes identifying the full directional response with a positive retiming of the existing visits. It leaves signed changes and the separate ordered probes available. A measured relation between proper time, spatial strain and those changes is still needed. The setting v is an analyser choice. This test supplies neither a moving frame in agreed spacetime nor the full normalized material stress for [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.metric_contact"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_metric_contact"
~~~
