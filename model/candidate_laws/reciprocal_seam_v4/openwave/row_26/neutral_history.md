# Can a neutral probe reveal the hidden colour difference?

**Yes for an inserted neutral upper, with exactly the same reading for a vacancy.** At the third count holder 481 separates the [two preparations](history_control.md) by .000194987 in probability. Copying one electric bit at the first count and ignoring the answer erases the difference. A separate freely propagating field with a matched initial distribution cannot read this difference through the unchanged bridge charges.

[Registered simulation](neutral_history.py) · [Rates and pins](neutral_history.json) · [Independent interference test](test_neutral_history.py)

## 2a · A matched insertion

Use the [Level 4 path](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On fresh copies prepare the minus and plus colour distributions. Supply a neutral upper at the previously vacant 482. It contributes zero charge. Before starting the continuing counts, book one whole exchange on the [483–482 bridge](star_placement.md). The outgoing field from 483 to 482 goes from 6 to 5 in thirds on both preparations. The original colour at 483 now stays at 482 with all its correlations. Hold that branch fixed and do not read it.

The four active fields at launch are still 2,3,4,−1. All five holders count from this new release, using A on links 1 and 3, B on 2 and 4. Ask once per trial where the upper is found. At 481 the alternative charge test is zero versus +1 in thirds. A fresh copy can instead test the field on 481→483. It reads 3 if the upper lies on the first three sites and 4 otherwise, by summing the conserved charges. Retain every trial.

| Probability of upper at 481 | Minus | Plus |
|---|---:|---:|
| After A | .49981734 | .49981734 |
| After AB | .24995525 | .24995525 |
| After ABA | .40372411 | .40391909 |
| After ABA with unread first cut | .25002420 | .25002420 |

At count three the mean cut reading changes by −.000194987 in thirds. An error of .00005 per binary rate leaves a probability separation above .0000949. This is a resolution target for the simulated probabilities. Counts four and later are unnecessary.

## How a charge comparison reads a colour correlation

Rank the four remaining colours from left to right. A hop of the upper preserves their order. Off the upper, each active pair of colours undergoes the [equal-charge partial swap](../../SPEC.md#the-local-comparison) V. Let a,b be the two layer matrices for the upper position if all four colours were identical, keeping the full electric phase. Write positions from 1 to 5 and Vᵢ for ranks i and i+1.

The first two visits give distinct paths to every reached position, so positional probabilities through count two depend only on a,b. Two paths reach 481 at count three. Both stay on the middle two sites during B. Their combined colour amplitude up to a common final unitary is

    x V₃ V₁ + y V₂ V₁,
    x = a₃₃ b₃₃ a₃₄,       y = a₃₄ b₄₄ a₄₄.

The squared norm contains an interference term sensitive to the four-colour input. Recording the cut after A distinguishes the two paths. Summing over both records gives |x|²+|y|². The independent check builds these matrices on five positions and four colour ranks. The main calculation propagates all 405 words by the registered generator. Replacing the supplied upper by a vacancy preserves every positional and field probability by the [neutral label symmetry](neutral_control.md). A load test distinguishes the two probes.

## Why this supplies no neutral light response

Without the insertion all five charges are +1. The registered tree release keeps every field fixed. Its clock schedule and charge record alone have no dependence on the colour distribution. The [experimental joint field](../joint_field/ACTION.md) also factors here. Every active stock swap has zero charge write and the field generator acts independently. With the insertion, even the changed charge writes are on [true bridges](../rest_reference/field_blind.md) of zero signed face incidence. The changed longitudinal electric readings follow the stock positions. There is no transverse drive from these edges.

With factorized evolution any field-only history on a common transverse marginal has identical probabilities on both preparations, even with initial correlations. This includes adaptive field tests independent of matter outcomes. To predict identical **joint or conditioned** readings from this argument would require further independence. A correlated initial field, feedback, or a different coupling requires a separate test.

**2b · Limit.** The insertion changes the local charge preparation and may change subsequent work. The difference occurs after the first arrival and survives replacing the material probe by a vacancy. It does not measure an optical delay, proper clock rate, gravitational force or stress.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.neutral_history"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_neutral_history"
~~~
