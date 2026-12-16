# One held reply at each of two origins

**Neither static electric ruler predicts the held face response through a common travel scale and offset.** Even after removing separate filters at the sending and receiving faces, the two origins disagree on the length ratio they would require. The test concerns a specific map from field responses to distance.

[Inputs](eleven_faces.json) · [Seven placement calibrations](../row_26/seven_echo.json) · [Computation](registered_ratio.py) · [Scores](registered_ratio.json) · [Checks](test_registered_ratio.py)

## 2a · Which teams compare

Use the [matched registration](eleven_faces.py), release `20261203-electric-seams-v1`, seed 2026120202, shot zero. The 210 cumulative responses agree on r3000 and r13952. These are simulated free face signals with parked matter. The calibration of the separate placement probes uses r3000. The extract pins both manifests, the raw lag digest and the common identifiers. Names follow the motion order GABCDEHJKLF. In particular E is 1597177737, F is 1597177414 and **H is 1597177742**. A is 1597177764, J is 1597177432 and G is 1597177767.

Each endpoint uses its one incident face absent from the other endpoint's face set. The tests verify disjoint participant lists within each pair. Teams compare opposite pilots in both directions and at each emitting face itself. Use one free face update per matched continuing write, initial value j=0. For the area-normalized cumulative signed replies u, compute

    Fᵢⱼ(z) = Σₙ uᵢⱼ(n) zⁿ,    n=0,…,209,     z=1/2,3/4,
    Cᵢⱼ(z) = Fᵢⱼ Fⱼᵢ / (Fᵢᵢ Fⱼⱼ),
    Tᵢⱼ = log[Cᵢⱼ(3/4)/Cᵢⱼ(1/2)] / (2 log(3/2)).

Any positive receiver factor times transmitter factor at each z cancels in C, including independent timing offsets that act as powers of z. Constant route gains cancel in T. This assumes the same endpoint responses on the self and cross trials. The two real decay weights emphasize early records. They give neither a sharp arrival nor a low-frequency speed measurement.

## 2b · Test the conversion before calling it range

If after endpoint calibration the reciprocal transfer is a constant amplitude times a common factor times exp[−2p(z)L], then T=a+bL for distance L. This includes a pure delay at unknown speed. Even the sign of b can be left free. Allow separate a,b at A and E.

Use the [four electric channels](../row_26/seven_echo.md) of P or Q. In integer pilot units take differences on AB, BC and DE. Weight each squared channel by half the reciprocal of its largest absolute difference on those legs. Project onto their span or use all four. At each of A,E the three incident placement differences sum to zero on exterior taps. Indeed the sum of the three launches is a vertex gradient, with zero circulation around every face. The free update leaves it fixed and the four taps miss the incident edges. This gives the missing J or F difference from the other two under the static unit-placement protocol.

In order (F,H,D) from E or (J,G,B) from A the resulting squared lengths are (.3,.8,1.5) projected and (.5,1,1.5) full. Reserve the middle reply in each triple. Predict T₂=T₁+q(T₃−T₁) with q=(L₂−L₁)/(L₃−L₁), respectively .512102 or .565826. This is a retrospective holdout from the estimator.

| Origin | Zero-based face pairs | T₁ | T₃ | Projected forecast | Full forecast | Held T₂ |
|---|---|---:|---:|---:|---:|---:|
| E | 8–10, 6–14, 9–7 | 3.89622 | 3.67765 | 3.78429 | 3.77255 | 4.02111 |
| A | 3–11, 6–4, 5–7 | 3.84211 | 3.66487 | 3.75134 | 3.74182 | 3.97200 |

**Uncertainty.** Suppose every cumulative input including numerical error is accurate to ε=10⁻⁵. For each F allow ε/(1−z) plus z²¹⁰(211−210z)/(1−z)² for the ideal free continuation. Indeed the area-normalized face Laplacian divided by nine has spectrum in [0,4/3] by the perimeter bound 6 times area and the edge-square inequality. Thus the [free recurrence](shear_face.md) is a Chebyshev polynomial of the second kind on [−1,1], bounded by j+1. For allowance e<F charge −log(1−e/F) per log. The four prediction residuals exceed .220 and their error bounds are below .00308. This sensitivity study assigns no achieved trial accuracy. Extra unobserved detector tails would need their own bounds.

The inferred q lies in [−.594,−.550] at E and [−.765,−.702] at A. Any common rescaling of the discarded normal gives the same two length triples (.3+.2λ,.8+.2λ,1.5) in squared units. The disjoint intervals rule out every such λ≥0, including the degenerate first-equals-third case by the resolved endpoint differences.

The tests recover either supplied ruler on control transfers with changed endpoint gains and delays. An extended face need not represent the named home as a point. Directional filters, scattering and geometry-dependent spreading can violate the tested conversion. This experiment does not convert the material clock, establish proper lengths or measure a source-dependent change in propagation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.registered_ratio"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_registered_ratio"
~~~
