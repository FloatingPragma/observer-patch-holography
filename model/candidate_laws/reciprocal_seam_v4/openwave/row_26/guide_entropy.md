# Can the seven regional entropies come from the measured sweep energy?

**One sign per holder at count five resolves both steady changes. Their regional entropy slopes exclude concentrating the entire sweep energy at the seven reported positions.** The exclusion assumes the specified sign register, a class of stationary references, equal-radius flat kernels in the calibrated chart and one common positive conversion to energy. It allows the energy changes at individual holders to have either sign. A distributed source or another register remains possible.

[Counts and slopes](guide_entropy.json) · [Reader](guide_entropy.py) · [Checks](test_guide_entropy.py) · [Independent signal response](../row_27/seven_probe.md) · [Gravity premises](../GRAVITY.md)

## 2a · One set of overlapping records

Use A…G on the [registered guide](seven_flow.md#2a--identify-the-holders-before-predicting-anything), release `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are prepared follow-ups. Supply one colour 2, six colours 1, equal charges, the fixed exterior at G, aligned trials, and continuing writes including waits. Measure before introducing any second tag.

Use the stationary changes X/7 and Y/7 at five from [the neighbouring comparisons](guide_balance.md). Let q be the normalized equal-amplitude sum over the seven mark positions. Each individual exchange leaves q unchanged. On a connected guide it is the unique such direction with zero odd price on every link, since the amplitude differences must all vanish. Mix this quiet preparation with a uniformly placed definite mark, discarding the choice. The reference is

    ρ₀ = (1−r) I/7 + r |q⟩⟨q|,      0 < r < 1.

It is faithful on this sector and fixed by every visit. This choice uses the zero-price comparison alone. It is a supplied reference. To realize two-sided variations, replace I/7 on its branch by (I±X/16)/7 or (I±Y/16)/7 and interpolate their probabilities. Divide the two endpoint frequency differences by (1−r)/8 to get the stated tangent slopes. Compute entropy slopes from those frequencies and the reference, not from a finite difference of endpoint entropies.

Each holder reads the local ± superpositions of 1 and 2. Retain all seven answers on the same copy. The following are marginals of that one joint record, with shared answers literally identical where the groups overlap.

| Centre | A | B | C | D | E | F | G |
|---|---|---|---|---|---|---|---|
| Sign word | AB | ABCF | BCD | CDEG | DE | BF | DG |

Choose write five, or any common distribution over five through eight on fresh copies. Condition the word entropy on the stop. Denote the total weight on six and seven by p. Use natural logarithms. A sign word σ of length m at the reference has probability

    2⁻ᵐ [1 + s Σᵢ<ⱼ σᵢσⱼ],       s=2r/7.

The sign amplitude of a given mark against the full word is its site's sign divided by √128. Hence a variation changes the regional word probabilities by 2¹⁻ᵐ times the sum of the real pair coherences' changes times their sign products. All single-holder frequencies stay fixed. The real pair change is therefore minus the change in the odd price. In the derivative −Σ δP log P₀ every pair has the same coefficient by permutation symmetry at the reference. Summing over the complete words gives the regional entropy slope 2hₘ times the sum of the changes of all pair odd prices inside the group, where

    h₂ = ln[(1+s)/(1−s)]/2,
    h₃ = ln[(1+3s)/(1−s)]/4,
    h₄ = ln[(1+6s)/(1−2s)]/8.

The [test](test_guide_entropy.py) checks every group at all four stops by propagating the marked inputs. The entropy slopes in X/7,Y/7 order, with a common factor 2/7 removed, are

| Group of centres | X | Y |
|---|---:|---:|
| A+E+F+G | 0 | (2−p)h₂ |
| B+D | 2h₄ | 4h₄ |
| C | 2h₃ | 2p h₃ |

At r=1/2 and write five alone, the actual slopes in nats at B are (.03412541,.06825082), and at C (.07297509,0). They distinguish both changes. For r=0 the reference words are uniform and all slopes vanish. That blind control would miss both changes.

## Separate action reading

On matched copies at eight use the six [stationary readings](guide_balance.md) at B,C and on CD,BF,AB,BC. The [incidence action](edge_action.py) on its continuous release branch gives the relative mean phase slopes per four-write sweep

    δΩ = (−.076873479092, .294614409672).

The two combinations needed below have opposite signs to the respective regional constraints. The check separately isolates all six roots x=cot(ω/2) of the [action polynomial](test_edge_action.py). On each such mode evaluate the polynomials X,Y in the sweep and its adjoint at exp(−iω), multiply by ω/7 and sum. The zero mode contributes zero. Interval arithmetic gives 2δΩ_X−δΩ_Y < −.44 and 4δΩ_X+δΩ_Y < −.012. Identifying this measured phase generator with total material energy in a common positive unit is a hypothesis under test.

## 2b · A conditional test of the common-stress premise G2

Take the [two-end chart](seven_flow.md) as a candidate flat rest slice. Neighbours are one unit apart. All other separations are at least 2b, with b²=(1+1/√5)/2. For open radii 1<R≤2b, the seven lists are precisely the holders inside each of the seven proposed balls. The chart and contacts alone do not establish proper balls. Ask whether the [flat modular kernel](regional_scale.md#2b--predict-the-coefficient-before-selecting-a-reference) π(R²−d²)₊/R could account for these exact slopes if all the changing energy lies at these holders and no varying exterior or other term contributes.

Let A denote the symmetric neighbour matrix. Write t=1−1/R², so 0<t<2/3. For each variation allow arbitrary signed point changes e with sum δΩ. A common positive conversion c, including the kernel scale, would require the seven entropy slopes S to obey

    S = c (I + t A)e.

An allocation may vary between stops if its sum is conserved and the same kernel and conversion apply. Then e in this equation is its average. No allocation is inferred by imposing symmetry. Eliminate all seven unknowns by assigning weights

    u = 1−t−t² on A,E,F,G,    v = 1−3t on B,D,    w = 1−2t+2t² on C.

The weighted column sums of I+tA all equal 1−4t². Thus the two weighted entropy slopes L must equal c(1−4t²) δΩ, even at the singular t=1/2. The measured table gives

    (7/2) L_X = 2h₄ v + 2h₃ w,
    (7/2) L_Y = 4h₄ v + 2p h₃ w + (2−p)h₂ u.

For the whole reference family h₂≤13h₃/9 and h₄≥9h₃/10. Differentiate in s and use the common zero at s=0. After clearing positive denominators these inequalities follow from 4−14s≥0 and 1−16s+78s²>0.

* At t≤1/2 the action requires 2L_X−L_Y≤0. Its measured value times 7/2 is (2−p)(2h₃ w−h₂ u)>0 because 18w−13u=5−23t+49t²>2.
* At t≥1/2 the action requires 4L_X+L_Y≥0. Its measured value times 7/2 is 12h₄v+(8+2p)h₃w+(2−p)h₂u. Divided by h₃ this is at most −5.4+4+p+(2−p)13/36≤−7/180 at t=1/2. Its derivative in t stays negative since it is bounded above by −36·.9+10·(2/3).

The violated inequality has margin at least h₃/90 in actual slope units. Each weight has magnitude at most one, so simultaneous errors below h₃/3150 per regional slope leave the sign exclusion intact with the stated action signs and fixed calibration. This is a deterministic tolerance. It does not include uncertain geometry, reference or departures from the assumed kernel.

This rules out one finite identification of material energy and regional entropy. An energy density spread between holders, additional register contributions or another geometry need independent calibration. The [Einstein premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) still require that calibration on common proper regions, controlled errors, a conserved physical stress and the area comparison.

## Does keeping the full regional density operator change the answer?

It can change a **single-stop** answer. Keeping both stops five and six still rules out the proposed energy placement.

Keep exactly the same groups and reference. On each group retain the one-mark block and the all-1 outcome when the mark lies outside. This latter outcome is a regional absence of the marker. All seven sites remain occupied. For a group of size m the all-1 probability is (7−m)/7. On its one-mark block the uniform vector has weight [1+(m−1)r]/7 and the m−1 orthogonal directions have weight (1−r)/7 each. The all-1 probability does not vary on the two changes. Thus the full von Neumann entropy derivative on this support replaces hₘ everywhere above by

    kₘ = ln{[1+(m−1)r]/(1−r)}/m.

The factor comes from the log ratio of the two eigenvalues and the uniform projector with entries 1/m. On these tangents the derivative can also be inferred from regional pair prices and the calibrated reference. The [two-setting reconstruction](seven_sweep.md) checks the full blocks. This is a comparison of proposed registers. Giving observers the operator entropy as their physical bulk entropy is an extra identification.

At r=1/2 the obstruction still holds for write five alone or equal mixing of the four writes. Indeed k₂/k₃<1.19 and k₄/k₃>.87. The first inequality test goes through, and for the second, the upper bound at t=1/2 for p≤1/2 is −6·.87+4.5+1.5·1.19/4<0. It decreases from there.

**Single-stop control.** At write six alone with r=1/2, the determinant L_X δΩ_Y−L_Y δΩ_X changes from positive to negative between t=.50155951125 and .50155951126. The [interval test](test_guide_entropy.py) brackets this root and checks c=L_X/[(1−4t²)δΩ_X] between 33.30039 and 33.30040 there. The kernel matrix has determinant (1−4t²)(1−2t²), so both allocations exist by ordinary inversion. The radius is about 1.41642. These fitted parameters lie close to a singular kernel. This example establishes compatibility at one stop only.

**Held comparison.** At every 0<r<1, k₂/k₃≤3/2 by monotonicity of the logarithm. Switching from five to six changes L_Y by 2(2k₃w−k₂u)/7, strictly positive since w>0 and 4w−3u=1−5t+11t²>0. The same radius, conversion and conserved total would require zero. Even allowing the energy allocation to move between stops cannot resolve that conflict on the specified fixed survey.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.guide_entropy"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_guide_entropy"
~~~
