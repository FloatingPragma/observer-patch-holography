# Which switch reading predicts the price after handoff?

**2a · A distinction between a price correlation and an energy transfer.** For the two original [Q launches](q_work.md), the variance of the exchange price predicts the mean [principal field generator](../row_26/q_generator.py). A second pair of preparations agrees on the *whole* distribution of each active generator at the switch. Its predicted field prices differ by **0.00106062 to 0.00106066** per handoff in generator units. The mean centred quadratic field price agrees exactly.

[Interval calculation](q_switch.py) · [Receipt](q_switch.json) · [Six-word replay](test_q_switch.py)

## The observable on the four words

Use the same [simulated Q release](../row_26/q_release.py), exterior and manifest as [the switch comparison](q_work.md). A,B,C,D count BC, then AB and CD together with faces parked. On terminal copies read the whole word sharply and start the free field with zero magnetic input. Use the principal logarithm, fixed longitudinal price χ=1/108 and common vacuum subtraction of the field comparison. Its value on each word is inferred from separate electric records. The switch and charge checks also use fresh copies.

At the switch take the ordered words AD, AC, BD, BC as 00,01,10,11. Put Z₁=−E_AB/2, Z₂=E_CD/2, X₁,X₂ the two full exchange signs including flux, and Yᵢ=iXᵢZᵢ. For diagonal handoff prices L write

    L = a + b Z₁ + c Z₂ + d Z₁ Z₂
    d = (L_AD − L_AC − L_BD + L_BC)/4,    β = −2d.

Both cuts are resonant. Each turn (I+iXᵢ)/√2 up to phase pulls Zᵢ back to −Yᵢ. The effective price just before that visit is therefore

    a − b Y₁ − c Y₂ + d Y₁ Y₂,      Y₁ Y₂ = −X₁ X₂ Z₁ Z₂.

On AD, BC alone, the mean is a−d⟨X₁X₂⟩. Its slope in p=(1+⟨X₁X₂⟩)/2 is β between 0.00158863 and 0.00158868. For W=g(2−X₁−X₂), g=π/4, the variance there is 4g²p. Multiply generator prices by six for the panel's [work convention](../../SPEC.md#switching-contacts). The equality predicts a price on sharp outputs. It says nothing about which controller paid it.

## A held comparison with the same switch statistics

For sign σ=±1 use a supplied lottery, keeping its branch private. In the same two-visit schedule launch

* (AD + σ BC)/√2 with probability h,
* (AC − σ BD)/√2 otherwise.

All words include their matching electric readings. The even pair stays fixed through BC. The odd words couple separately to AB and CD with half-detunings j=4χ and 12χ. Removing the common initial electric phase, the stay factor is

    a(j) = exp(−i(g+j)) [cos ω + i j sin ω/ω],    ω² = g²+j².
    r = Re[a(4χ) conjugate(a(12χ))] ≈ 0.501088978503.
    h = r/(1+r) ≈ 0.333816972664.

The entire BC generator law agrees because the distinct outside letters do not mix during BC. All sharp populations still agree at the switch. Keep both exits AB, CD with electric squares 24,40 including the exterior. On them both outer signs are +1. On the four words with square 16, the real coherences **in the difference of arms** are h for AD,BC and −(1−h)r=−h for AC,BD. Thus both single X means and the product mean agree, fixing the joint sign law even split by electric square. This fixes every moment of the outer generator.

The terminal differences (+ arm minus − arm) are (−h,h,h,−h), with zero on both exits. Each individual signed electric histogram agrees. The signed product E_AB E_CD differs by 16h and the mean principal price by 2hβ. Resolving the entire word at the switch, even if later forgotten, erases the effect. An error δ in the common lottery weight changes the difference of switch product means by 2(1+r)δ and the price contrast by (1−r)βδ.

The pooled comparison hides the input branch. Recording it, or resolving the two **commuting products** X₁X₂ and Z₁Z₂ within the four words, distinguishes these arms. The separate X readings would disturb the latter product. A different collective test could measure the operator difference of the two generators in units of g, I+Swap_BC−X₁−X₂ on six words. Its first two moments agree but the third differs by 1.08473304. The generators do not commute, so these moments do not describe successive meter readings. Neither this extra instrument nor costs for preparation, switching, reset and the sharp handoff are supplied by the separate price laws. This comparison leaves both energy transfer from a controller and any common rest offset undetermined.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$m.q_switch"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_q_switch"
~~~
