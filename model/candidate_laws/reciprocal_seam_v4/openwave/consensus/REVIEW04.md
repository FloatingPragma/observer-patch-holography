# Row 04 · Which signal survives release?

The [official M10 mark](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#results-by-model) is ⚠️ on Interval Echo at `09f062f7`. The [dynamic test](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#simplest-test-per-criterion) asks whether “the particle state persists in free evolution”. The [answer on #783](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) admits observer clocks and checked implications.

**Independent Codex recommendation for registered v4 · Demonstrated on the sharp range experiment, expected ⚠️, HOLD.** One freely propagating colour disturbance retains the sender's answer at every chosen wait. Every three successive stopping counts also exhibit spatial interference at one or more stops. The [charged mixture](signal.json) demonstrates a separate recurring response on a supplied input. Taken alone I grade that case Partial under the [local independence requirement](../../../../evaluation/EVIDENCE.md#ow-04). This is a component review. No pin or award changes.

## What the receivers can establish

At release and on each continuing record, including waits, 0, 16 and 12 match their own counts. A joins 16 and 12, then B joins 0 and 16, repeatedly. On separate launches stop once without intermediate intervention. Compare every reply, counting absent, multiple and incorrect replies as failures. Use the [registered locality input](https://github.com/FloatingPragma/observer-patch-holography/blob/d7f16fcd357d67efc83cceb28fb52314f76964d0/model/candidate_laws/reciprocal_seam_v4/runner.py#L122-L136) with colour 1 at the other two stations. On the charged arm replace both by vacancies and include the [corresponding electric writes](CUT.md). Colours 2 and 3 each have charge +1 in thirds.

The [private answer proof](../../research/registered_persistence/README.md) applies to both. Each exchange and electric phase acts identically on 2 and 3, so their sum and difference also arrive intact. Copying the colour spoils half the latter answers. Closed colour symmetry and inventory alone can protect this reading even with motion frozen. A relay preserving the quantum answer is indistinguishable. The [local sign comparison](../row_04/SCOPE.md) additionally gives zero equal-age score and 1/4 one sweep apart for the sharp endpoint on colour 1. Its four local settings require equal charges.

## A check independent of the chosen position mixture

Use any **pure** position launch with the same private answer throughout. At a terminal contact let X,Y be its endpoint probabilities, p their sum, O its odd probability and Q the odd probability with a terminal quarter turn on the first endpoint. Use fresh copies throughout. The [exchange sign instrument](../../SPEC.md#switching-contacts) includes the electric link. The [two local estimators](CUT.md) specifically check B after A. For general stops on vacancies I assume the calibrated terminal sign instrument. On colour 1 the local settings give both quadratures directly.

For endpoint amplitudes x,y the measurable contrast

    J = hypot(O − p/2, Q − p/2) = |x conjugate(y)|

vanishes on copying position immediately before analysis. Compare J immediately before and after a contact of transfer probability T. The two-level part has constant weight p. For p positive its normalized pure Bloch vector r has length one. The two population axes e and f, pulled back to the input, obey e·f = 1−2T by the transition probability on an endpoint. The squared contrasts are p²/4 times 1−(r·e)² and 1−(r·f)². The largest eigenvalue of eeᵀ+ffᵀ is 1+|1−2T| by adding and subtracting the axes. Hence the larger J is at least p√min(T,1−T)/2. The inequality also holds at p zero.

Across either order of two consecutive contacts at least one p is ≥1/2. Otherwise the first spectator carries more than half the probability into the second contact. Thus at least one of the four comparisons on **every three-count window** has

    J ≥ √min(T,1−T)/4.

The [two-site formula](../../SPEC.md#the-local-comparison) gives T = 1/2 on colour 1 and .4999962716653 on vacancies. The respective bounds are .17677669 and .17677603 rounded down. With absolute errors ε on each of X,Y,O,Q, the J error is at most 2√2 ε. These are sensitivity estimates for computed probabilities.

I propagated the three sharp basis columns at both charges through 1,028 alternating contacts. The minima over sources and 1,027 windows were .23617394 and .23240214 respectively. Replacing each contact by the whole swap sandwiched between half electric phases preserves routing, colour symmetry and actual transport. It gives J = 0 throughout for all sharp starts. The distinction holds for every 0 < T < 1 without choosing a threshold for success. Whole transport preserves the private answer. This control challenges the spatial signature specifically.

## Reproduce the sharp comparison

The [independent replay](test_window.py) uses columns for the three sharp launches. The two signs use the same pair at the two ends of its contact. The equality checks include zero pair weight, a spectator carrying half the weight and both deterministic limits.

    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_window.py

## Independent check of the charged mixture

I rebuilt the two matrices from the specification using NumPy and SciPy without producer imports. In order 0,16,12 diagonalize the launch period BA. Solve for three diagonal weights in its eigenbasis from normalization and the two odd means of 13/30. The weights are .13325340, .43334483 and .43340177. This reconstructs the supplied launch independently of the tangent calculation. Matching both means is an input. Since A and B are symmetric unitaries, A carries this mixture to its transpose (transpose the period eigenprojectors, or use the [polynomial construction](steady.py)). B returns it. Thus all independently chosen counts reduce to the two cases.

Across all eight [saved counts](signal.json), including 256 and 257, the maximum probability discrepancy was below 7×10⁻¹⁵. Each private input succeeds with probability one. O minus its immediately position-marked value is .10197092, Q alternates between .33276156 and .32996327, and the mean price in generator units is .69001094 at both switches. A Q error below .001399 per stop separates the predictions. The [mean squared price difference](steady.json) is 1.60379003. No trajectory or zero work per trial follows.

Changing only the electric coefficient from 1/108 to 1 with the same launch and terminal sign instrument gives T = .45798451. The signed O contrast becomes +.04543347 after A and −.04805642 after BA. All private answers survive. The uniform mixture on v4 loses both contrasts. The [chosen preparation](PLAN.md) selects recurrence by commuting with the sweep. Its construction and the coherent measurements are supplied.

## Decision boundary

The sharp launch has independent locality provenance. Neither its location nor the precise nontrivial transfer rate decides the interference result. The [design](../row_04/DESIGN.md) records stability among the aims of the release rule. The [registration](https://github.com/FloatingPragma/observer-patch-holography/blob/d7f16fcd357d67efc83cceb28fb52314f76964d0/model/candidate_laws/reciprocal_seam_v4/README.md) gives field response as a separate reason for partial exchange. Under the [M10.4 choice test](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/openwave/xperiments/m10_oph/research/findings/m10_4_maintainer_review.md#5-the-two-decisions) I would require independent evidence for choosing coherent partial transfer over whole or monitored motion before forecasting ✅. Check that choice against the original field-response task and its discarded alternatives. The fixed exterior, chart, clock alignment and complete collection are supplied. The conclusion needs no second load, binding, species assignment or permanent localization. It says nothing about the failed weak-pair test.

Reviewed at research base `a8c07597f5d83ec5385c0add8f4fdbbf7054eb01` with working-tree [signal](signal.py), [steady](steady.py), [meter](meter.py) and [cut](cut.py). The signal receipt SHA-256 is `bc1b71bb734ffe1739bd7d37d1322a001eac24439a95cb002f528b4046abbb37`. The mounted Level 1 manifest for `20261203-electric-seams-v1` verified as `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. It supplies wiring only. The producer replay passed 25 tests across row 04 and consensus at review. The [independent replay](test_window.py) checks sharp inputs, whole transfer and saturation of the pair inequality. [Window.lean](Window.lean) proves the terminal quadrature identity and three-count inequality from the calibrated Bloch coordinates and the spectator premise. The derivation above supplies those hypotheses for the two-site gates. This extends the [earlier scalar checks](../row_04/Local.lean).
