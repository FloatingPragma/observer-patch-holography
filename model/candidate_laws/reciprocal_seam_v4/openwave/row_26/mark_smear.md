# Can slower angular refinement keep the central return?

**No refinement that retains the ordered free scalar limit on smooth tests can keep a nonzero source derivative in the shared-colour return.** The source and both probe windows are themselves smooth tests of that same field, exactly on the sampled clock. There is also a direct bound covering the borderline N² max w = O(1), without assuming a field limit.

Keep C's [two separated sign windows](mark_tail.md) on the [signed pulse](mark_limit.md). Use real smooth compact windows, fixed as N increases, in increasing m. Keep the same labels, gains and angular weights on the blank and loaded arms. The result concerns **linear probes** of the E,D currents under that calibration. Neither a new physical identification of the events nor a new equation of motion enters.

## A smooth representative at every mesh

Use the [directional projection](../row_28/current_field.md) with blank gain m and delay s=m−ν·X. Given a smooth compact time profile f supported strictly inside (0,1), take a radial cutoff χ equal to one near zero and zero beyond a small radius. With r=|X| and u=m−r choose the coordinate test density

    F(m,X) = [χ″(r) f(u) − 2χ′(r) f′(u)] / (4π r m).

It is smooth, zero near the centre and supported inside |X|<m<1 for a sufficiently small cutoff. The supports of different windows can be kept separated. Integrate m F on the plane m=s+ν·X. Writing H(r)=∫_{s−2r}^s f(v)dv, the result for **each** direction is

    ½ ∫ [χ″ H − 2χ′(f(s)−f(s−2r))] dr = f(s),

by H′=2 f(s−2r) and ∫χ′=−1. This is a sign-changing test weight. The [check](test_mark_smear.py) integrates the original plane projection on the actual wide clock grid and tests omission of 1/m.

The field uses √π/(2π) times the sum of sampled directional currents with weights √wⱼ. Thus f=2πg realizes the source insertion S, where g is the sampled compact primitive. For a central measurement averaged with a time density h use f(s)=s h(s). The latter m factor supplies the calibrated endpoint gain. The identity is for the **fixed** apparatus in the reference chart, without assuming that recalculated null planes describe a perturbed geometry.

## Which moment matters?

Write A,B for the early and late smeared probes. By the [commutator identity](mark_tail.md#a-uniform-obstruction-for-linear-probes) the load derivative of the retarded reading times 8π is

    16π Im [⟨S† B A S⟩ − ⟨S† S⟩⟨B A⟩]

in blank expectations. In a Wick limit the two remaining pairings are complex conjugates. This requires only the indicated ordered fourth moment and its two-point inputs. The exact representation above puts all of them in the smooth test class of the original scalar. It avoids both an unsmeared point limit and an interchange of a load derivative with a field limit. With a different probe colour one needs the corresponding **joint** moment. Free two-point data alone do not establish it.

## An independent bound at the borderline

For the original independent directions and the same fixed smooth profiles, the magnitude of the derivative is O(N^(5/3) Σ wⱼ²). Here is a direct bound on the individual channels.

1. On one padded pair of paths write ψ for its unnormalized occupied packet. In the [two cell momenta](mark_dark.md) k,l in [−π,π], at any wait before boundary effects,

       ‖ψ(k,l)‖ ≤ C_L N |l| [1+N(k²+l²)]^(−L).

   Indeed the D launch contains 1−exp(il). In the two equal bands the joint eigenphase has distance θ(k)+θ(l) from zero modulo 2π, with sin θ=sin²(k/2) and 0≤θ≤π/2. In opposite bands the distance is at least π/2. Both bounds dominate a positive constant times k²+l². Summing the sampled g against each phase gives the stated decay by L discrete differences of total absolute size O(N^(1−L)), together with the trivial O(N) bound. Waiting only rotates the spectral components.

2. For L≥3, Fourier inversion in k followed by Parseval in l bounds any one-site population by a constant times ∫(∫‖ψ(k,l)‖dk)²dl = O(N^(−1/2)) by scaling both momenta by √N. The exchanged order gives the other path. Also ‖ψ‖=O(1). These estimates use paths with room for the whole experiment, so the infinite-path calculation agrees on the finite cone.

3. Partition a probe sum into O(N/H) overlapping smooth blocks of length O(H) sweeps with coefficients bounded by a constant and first differences O(1/H). For example use translates of a fixed compact smooth partition of unity in n/H. Each block operator has norm O(H). Its norm **on the blank** is O(1) by the [zero sum and decay](../row_28/guide_current.md) of the ordered covariance W. For real coefficients aₙ extended by zero the squared norm is −½ Σₗ Re Wₗ Σₙ(aₙ₊ₗ−aₙ)². The inner sum is O(min(l²/H,H)), and |Wₗ|≤C/(1+l²).

4. In the frame at block start its entire support lies on O(H) sites by finite propagation. The component of ψ with a mark there has norm O(√(H/√N)) by step 2. On the complementary component the block sees exactly blank inputs on its support. These projections are estimates, with no measurements on the pulse. The output norm per block is O(1+H√(H/√N)). Take H of order N^(1/6). Summing norms gives O(N^(5/6)) for each smeared probe on ψ.

Cauchy–Schwarz now bounds the occupied two-probe expectation by O(N^(5/3)). The blank subtraction costs O(1). Distinct directions commute and each single-channel derivative carries two factors of wⱼ, one from the source and one from the matched probes. Hence the bound vanishes whenever N^(5/3) Σ wⱼ²→0. It also holds for the same windows on colour 3, whose blank covariance is identical. No bound here covers arbitrary sharpening windows, load-dependent reconstructions or interactions between directions.

A nonzero limiting **imaginary connected** response on this protocol therefore requires departing from the joint free moment claim even at slower angular refinement. This does not equate a field's self-response with propagation of an independent test signal.
