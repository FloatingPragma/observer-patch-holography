# Send the pilot before the charges move

**P receives a different reply to the same signed pulse when the prepared colours change.** The difference survives a common gain correction. At material mark 8 three pulse settings suffice to infer four independent changes of the stationary preparation. The two field legs keep exactly the same transfer. The change occurs during the intervening material release.

[Response table](incident_return.json) · [Calculation](incident_return.py) · [Independent path checks](test_incident_return.py) · [Pilot after release](joined_light.md) · [Passive comparison](../row_26/remote_volume.md)

## 2a · One incident field write and one return write

Use the [joined release](../row_26/joined_probes.md), Level 202 radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The registration is archived. Preparation, pulse, alignment, holds and handoffs are supplied for these simulated trials. Each stop uses fresh copies.

1. P 1549354416 sends a flux displacement 3σr at port 0 with σ=±1 or 0. Here r is the signed incidence of P0, and s that of G3. Hold the initial charges with the joined electric readings and zero other links. Their face curl vanishes because GH and GI have opposite incidences and equal readings. In the [registered field step](fork_light.md) both faces of P0 have weight one. One field write therefore adds σr to the face potential. The electric change is an integer sum of closed boundaries. Only GH and GI on the tree change, by σ and −σ. Their new readings are −1+σ and −1−σ. Keep the compensating exterior loops.
2. Hold the transverse comparison. Use these sharp electric inputs for the unchanged [tree release](../../SPEC.md#the-local-comparison), including idle electric prices. Each holder counts n continuing records from the material start, waits included. Repeat (CB,GI), (CD,BF), (DG,BA), GH. No intermediate observations or choice based on a colour label.
3. Stop the matter, carry its terminal electric writes to the field comparison and take one field write with the stored magnetic input. P subtracts the result of the same launch with the matter held throughout. This removes the direct pilot and leaves exactly Y=−4T/9 at P0, where T marks a lower at H minus one at I. Indeed the additional curl is 4T s, just as in [the unprobed test](joined_light.md). Use the same stopping and charge-sector readout convention. The handoffs can be performed by recording and repreparing sharp inputs. They supply no continuous quantum evolution of matter and radiation together.

## Which part of the return changes?

Take the half difference Kₙ of mean Y at plus and minus launches on each preparation. It cancels emission that is independent of the incident sign. Equivalently randomize σ with probabilities (1±λ)/2 and take the slope in λ. This is a finite change in incident amplitude. No derivative at zero field is assumed.

| Material stop n | Kₙ at reference | Kₙ high minus low |
|---|---:|---:|
| 4 | .00007950309 | 0 |
| 5 through 7 | .00015900618 | 0 |
| 8 | .00802477257 | −.00001896702 |
| 9 | .01791374673 | −.00003587952 |

High and low are the [first cosine](../row_26/nested_screen.md) at ±1/8. Before 4 no lower reaches either leaf. Through 4 every used bond is new, so the charge layout specifies every lower transfer and the colour turns preserve norm. At 5 a lower can reach I only through DG3 and a stay on GH4. The two signs interchange the GH and GI transfer probabilities, giving K₅=2K₄. No further leaf encounter occurs until 8.

**A timing comparison.** The share K₉/(K₈+K₉) rises from .69058484751 to .69066190609. Both entries are positive. A common positive multiplier on the two replies cancels even if it varies between preparations. With absolute error ε on each K, the share error is at most ε/(.02589−2ε). Thus ε below 8×10⁻⁷ resolves this difference. The marks index two release durations on different copies. This measures the shape of a signed response across those durations. It does not count first detections or establish a longer light flight.

**Controls.** Send through P2 with sign reversed. The incident tree readings and subtracted return at P0 agree despite a different exterior. A P8 launch has equal flux norm but zero first-write overlap with the tree, so K vanishes. With CD idle, retaining its phase, the first cosine slope of K₈ changes sign. In the joined release even the [first direction holding both triples fixed](../row_26/joined_probes.md) moves K₈ by −.00002530730 per dial unit. That response vanishes with CD idle. An inference from K₈ alone to either triple entropy would therefore fail.

## 1 · Why three settings at 8 suffice, and two fail

Restrict to the first four cosine variations in an open neighbourhood of the reference. Take the four differences from reference of mean T at σ=+1,−1,0 and the frequency of Y=+4/9 at zero. Read the first two calibration rows in the [table](incident_return.json) and the last two from [the passive record](../row_26/joined_probes.json), T8 and positive_P0_at_8. Use the four cosine columns. The inverse has maximum absolute row sum below 63,000. The [test](test_incident_return.py) verifies this directly with 144-bit intervals on the [permutation sums](../row_26/probe_paths.md). The direct calculation independently propagates each occupied colour inventory. The interval replay encloses the reference and four cosine coefficients for both signs at 8 and 9 within one table unit of 10⁻¹².

Why is each additional launch worth at most one more number? All passive exterior readings after the single stop factor through T. Its distribution is fixed by the mean and the positive Y frequency. In the [two paths for that frequency](one_sign.md) only the common factors on GH4, GI5 and GH8 acquire a changed transfer modulus. The early alternatives interfere with the same relative phase because they have the same GH and GI charge histories. In the notation there, replace the gain g by

    g(σ) = g · C(σ)/C(0),
    C(σ) = |a_(−1−σ) t_(−1+σ) t_(−1−σ)|².

Every positive-frequency change is therefore proportional to the same B switch change. Two fixed sharp incident settings give at most three independent numbers on this four-dimensional family. This minimum concerns these stops, one pass of the incident field, and no extra readings on the tree.

**Held prediction.** Use the inverse on the four mark-8 differences. Apply the independent G switch row and the mark-9 response row to the inferred dials. At (1,−2,3,−4)/160 this predicts changes of +.00040027106 in the G switch probability and +.00000609439 in K₉. With exact calibration the respective error factors on a uniform absolute error in the four differences are below 1664 and 5.05. This is a model cross-check. No experimental sample accuracy is claimed.

## 2b · Scope of the clock comparison

P fixes the incident sign before any material reply. G and the two leaves can check the incident readings separately. Reversing a pilot only **after** release leaves its signed transfer unchanged. The new result tests a charged material response between the two legs. A change in launch strength, timing of the holds or detector gain between stops would need its own control. The field marks and material counts have no independent calibration here as one elapsed proper interval. Predicting bending, proper area or an interaction strength varying with physical momentum requires additional comparisons.

Run from the repository root with one BLAS thread.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.incident_return"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_incident_return"
~~~
