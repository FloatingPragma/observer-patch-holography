# What a sequence reveals beyond all three regional readings

**At every undisturbed count each consecutive triple gives exactly the same statistics on the two preparations. Observer 481 distinguishes them by comparing two records six counts apart.** The active duration price, three regional modular readings and six contact-timed tag contrasts agree. The entropy derivative for the five-holder register differs.

[Inputs and rates](history_control.json) · [Construction](history_control.py) · [Checks](test_history_control.py) · [Earliest detectable difference](../row_27/hidden_signal.md)

## 2a · A comparison on the same clock

Apply the [single-observer reader](single_history.md) to the verified Level 4 path, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use separate simulated copies. Compare the same colour at release and after n continuing records. Count every trial. No measurement intervenes. The launch reading is essential. A single terminal reading still gives each colour with probability 1/3.

| n | Minus | Reference | Plus |
|---|---:|---:|---:|
| 1 | .69403099 | .69403099 | .69403099 |
| 2 | .53636596 | .53636596 | .53636596 |
| 3 | .44967433 | .44964460 | .44961486 |
| 6 | .37448101 | .37397802 | .37347504 |

The separation at six exceeds .001, robust to .0001 absolute error on each match frequency. The [earlier pulse test](../row_27/hidden_signal.md) resolves the difference at three visits. Its first two visits are blind even with arbitrary local interventions of the specified kind.

For [the whole modular comparison](history_entropy.md), the expected fixed reference score on plus minus that on minus changes by **−.00030038 nats**. The nine return frequencies at 481 alone reproduce the separate joint reading. With .000001 error on each frequency, the propagated error on this difference is below .000070. This is the entropy derivative at the reference in the direction from minus to plus. The three smaller registers each have zero derivative in the same direction. The larger reading needs correlations absent from any one instantaneous triple.

## Construction and control

Take F=BA with the common phase removed as in the [overlap preparation](overlap_reference.md). Within a common binary plane put W=4F and form

    D = 4700 I + Σⱼ aⱼ(Wʲ+W†ʲ) + bⱼ(Wʲ−W†ʲ)/i,
    a = (−18,50,0),   b = (576,25,125),   j = 1,2,3.

Both terms at each j are summed. These coefficients come from the nullspace of the three partial traces at both visit phases. Add or subtract D/40000000 from the plane reference and average over a common rotation into three colours. The plane reference has least eigenvalue above .000699 by the [rational bound](test_overlap_reference.py). The perturbation norm is at most 27852/40000000 = .0006963 by the triangle inequality. Its trace vanishes, so both inputs are positive and normalized.

Since every term commutes with F, two visit phases suffice. After removing the denominator 2520 of the average plane projector, the replay verifies vanishing partial trace on all three consecutive triples before A and after A by Gaussian integer calculation. This includes all off-diagonal entries. All undisturbed local measurements on one triple therefore agree. Comparisons across several regions, measurements after an earlier record, and interventions with a larger causal reach need separate tests. The [contact-timed prompts](live_prompt.md) agree by direct propagation.

**2b · Consequence for a shared description.** Keeping only the three instantaneous registers and their changes over undisturbed counts loses information available to a single observer. A geometry inferred solely from these inputs could predict the same readings for both preparations only for an instrument insensitive to the extra correlations. This test measures a colour history and a modular difference. It supplies no implication from that difference to physical stress, area or attraction.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.history_control"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_history_control"
~~~
