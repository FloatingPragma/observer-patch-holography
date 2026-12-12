# What changes when the meter includes the whole field?

**At continuation probability ½ the electric price has already passed half its long-wait value. The full field work has reached only 45.65%.** The same openings and free steps give different half points because a terminal exchange changes the magnetic cross term of the conserved quadratic too.

[Electric comparison](README.md) · [Calculation](work.py) · [Receipt](work.json) · [Independent checks](test_work.py)

## What the observers compare

Use the same 13 receiving contacts, 14 disjoint writers and 16 contexts as in the [original experiment](README.md#two-openings-and-one-terminal-comparison). The receipt binds that input and the Level 202 manifest on release `20261203-electric-seams-v1`. As there, only the openings are archived. The later readings use the declared [c2–c6 construction](../../../SPEC.md#declared-construction) on continuing local records. This follow-up was designed after the electric results were known.

For each terminal appointment compare the field work on copies with and without the final exchange. Keep its two directions separately, reversing the reported sign on the reverse crossing. Subtract the comparison on the writer's zero outcome from that on its transfer outcome. The other reports stay fixed. Attribute no price to the external controller.

Write E for the signed electric readings in thirds, B for the magnetic field, A for the diagonal face areas and C for oriented seam-by-face incidence. The [c5 work convention](../../row_13/work_record/energy_reference/README.md#the-field-price-has-a-spectrum) is

    H = (EᵀE + BᵀAB − EᵀCB/3)/18 .

For the quantized field use the symmetric product and subtract the common vacuum. The terminal exchange adds the signed electric shift J and leaves B unchanged. Thus the mixed reading uses only differences of means, obtainable on separate copies. Write Δ for writer on minus off and W for the previous electric price.

    Wₙ = JᵀΔEₙ/9
    Hₙ = Wₙ − JᵀCΔBₙ/54 .

The first free update already distinguishes these prices. For writer 1365652374 and receiver 1365652459 they are +1/9 and +1/18. The phase measured in the original study uses the seam-local electric factor. Substituting Hₙ into that phase formula would change the experiment.

## A second prediction for the very same waits

The registered update gives CΔBₙ = 3(ΔEₙ − ΔEₙ₋₁) for n ≥ 1. At launch the magnetic difference is zero and the exchanges are disjoint. Consequently

    H₀ = W₀ = 0
    Hₙ = (Wₙ + Wₙ₋₁)/2   for n ≥ 1.

Both prices have the same long-wait mean. In units of that mean, the [geometrically scheduled response](PROOF.md#an-independently-adjustable-scale) at continuation probability q becomes

    F(q) = 7q/(9 − 11q + 9q²)
    F_H(q) = (1+q) F(q)/2 .

| q | Electric square | Full work | Full work starting one record later |
| ---: | ---: | ---: | ---: |
| .4250 | .499947 | .356213 | .838147 |
| .4251 | .500093 | .356341 | .838253 |
| .5000 | .608696 | .456522 | .913043 |
| .5313 | .652907 | .499898 | .940896 |
| .5315 | .653186 | .500177 | .941067 |

Both immediate-start curves increase strictly. The full-work half point is (9 − √63)/2 ≈ **.53137303**, compared with **.42503602** for the electric square. Direct rational replay of 238 writer and appointment combinations through count 16 brackets the new half point between .5313 and .5315. The omitted tail is bounded by 2.12 q¹⁷ because each normalized work value averages two electric values with that same magnitude bound.

Starting one record later divides each curve by q. The delayed electric comparison stays above half throughout. The delayed full-work curve crosses half at **1 − √7/3 ≈ .11808290**. These changes require no alteration of the interaction strength. OW-23's intrinsic coupling and charged onset remain unresolved.

## Replay

From the research root in the model environment, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.free_crossing
python3 -B -m "$m.work"
python3 -B -m unittest -v "$m.test_work" "$m.test_crossing"
~~~

The independent check subtracts complete quadratic prices on both crossing directions with a common incoming magnetic disturbance. It also sums all three half-point schedules through 120 terms. The comparison concerns bill differences. No simultaneous sharp reading of noncommuting quadratures is assumed.
