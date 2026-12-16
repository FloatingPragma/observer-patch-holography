# One exposure angle resolves the two-arm turn

**A single π/6 setting recovers the 35 colour square in [2.8716,2.9147] from simulated sign counts.** A half-turn gives a simpler split, 11/25 versus 1/2 in the raw contrast ratio, but misses a reversal of one arm. The comparison uses a redistribution of the visitor. The inferred square stays fixed.

[Calculation](one_setting.py) · [Synthetic counts](one_setting.json) · [Independent checks](test_one_setting.py) · [Full angular comparison](colour_range.md)

## 2a · What the observers record

Use [the 1235 charge release](charge_profile.md), Level 202 r13952, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. X (1370899760) starts the colour visitor, with [balanced exterior](../row_27/visitor_balance.md) and zero active fields. On the six neutral sites prepare I/20 ± U/40 where U complements the words with three uppers. After seven continuing writes including waits, the plus arm gains δ = .000610207 at 4 and loses the same probability at 5 relative to the minus arm. The [charge receipt](charge_profile.json) supplies this check. The decoder needs only that this is the sole change and is nonzero. No terminal location enters the estimate.

Choose a common uniform port q per trial. With [booked pulses](../../charts.py) let Rₚ(θ) pair the pulse at p with opposite exposure at its antipode. Use D = R_q(π) and Gₚ = Rₚ(θ) D Rₚ(θ)⁻¹ D⁻¹. D acts as −I on the weak doublet, so Gₚ leaves every neutral spectator unchanged. On colours D = 2qqᵀ−I in unit-vector notation. Use signed π/6 pulses and repetitions. Supply coherent controls with their charge references restored, a common transported frame and a separate budget for bookings. Seven counts refer to free layers alone.

Use the odd-numbered endpoint's outward port for each link, Gₚ out and **its full inverse** back. The 3→5 turn is G₃⁻¹G₁ (subscripts are port numbers). Substituting G₀ for G₃⁻¹ gives the same tangent and different finite-angle means. These are distinct instrument choices.

On fresh copies choose reference a = 3 or 4. Let Vⱼ be the ordered product from 1 to j. Apply Vⱼ Vₐ⁻¹ locally at each possible destination after release. Equivalently start with Vₓ Vₐ⁻¹ and conjugate each contact by its local word so the outward crossing carries G and the return its inverse. On a tree, all paths to j give the same product. Use a second independent uniform port for preparation and analysis of the circular colour sign as in [the spoke trial](../row_27/spoke_trial.md). Pool all terminal locations and use a fair sign on zero. For rotation M the averaged sign equals tr(M)/3. Use identical gain at the two references and offsets fixed between preparations.

## Why one angle suffices

For either one arm or two, cyclicity reduces the trace to a product of two half-turns. The sign averaged over the analyser is `(4(qᵀRq)²−1)/3`, with R the one rotation or the relative rotation of the two arms. For its angle cosine z, the quadratic form is z+(1−z)(q·n)² with rotation axis n. The twelve q have second and fourth moments 1/3 and 1/5 along every n, checked tensorially. Hence the sign mean is

    F(z) = (32z²+16z−3)/45.

Write c = cos θ and s for the square between two unit tips. The arm cosine is c. The relative rotation has half-angle cosine cos²(θ/2)+(1−s/2)sin²(θ/2), so its cosine is z = 2[1−s(1−c)/4]²−1. The two changes of mean are

    Δ₃ = δ[F(c)−F(z)],    Δ₄ = δ[1−F(c)].

At π/6, z decreases from 1 to 1/2 over 0 ≤ s ≤ 4 and F increases there. Invert Δ₃/Δ₄ uniquely. At π, s and 4−s agree. The native s = 2+2/√5 gives F(z) = −3/125, versus −1/15 for planar s = 3. Both have F(c) = 13/45.

## Resolution and controls

Each entry uses four independent binomial draws of 2⁴⁷ signs each, rows +,− and columns 3,4 in the receipt. They represent sampling targets. The simultaneous allowance .000000401 per mean covers all 24 draws with risk below .001 by Hoeffding and a union bound, including rounding of the simulated probabilities. Propagate twice this allowance on each difference, requiring a resolved denominator.

| Control | π/6 square interval | π raw ratio interval |
|---|---|---|
| Registered colour words | [2.8716,2.9147] | [.4372,.4427] |
| Reverse port 3 on 45 | [1.0992,1.1133] | [.4375,.4429] |
| Synthetic planar axes | [2.9767,3.0218] | [.4971,.5027] |

The planar comparison centres and renormalizes the three colour generators while retaining the same visitor law. It models an alternative calibration. The [stopped field](../row_27/guide_scale.md) supplies the comparison square 3 separately. Recording presence at 5 at write 6 and ignoring the answer eliminates both changes at 7 by removing interference at 45. The ratio then ceases to exist. Neither a proper spatial unit nor a source-dependent change in light travel follows from the angular split.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.one_setting` from RER.
