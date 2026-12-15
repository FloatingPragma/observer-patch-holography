# What if each region has its own constant offset?

**At a uniform triple, every local entropy slope can pass a positive minimum-cut test if seven separate baselines are free.** A single extra vertex suffices. This explains why the [overlap exclusion](overlap_cuts.md) needs its restriction on offsets. The construction assigns costs from the target slopes. It provides a counterexample to an inference, with no independent geometric evidence.

## 2a · Which observations are held fixed

Use the [repeated nine-holder experiment](nested_screen.md) at a common stop on matched copies. Consider G, H, I and their four nontrivial unions. Write S for logical entropy and Z for the unresolved colour term on each region. At the reference every full marginal is uniform, so for **every** admissible first variation on these fixed registers

    dS + dZ = 0.

For fixed positive η prescribe a candidate boundary value for each region J by

    A_J = A_J₀ + (Z_J − Z_J₀)/η.

Then S + ηA has a maximum at the reference on every region because S + Z is its full entropy. This works jointly for all nearby preparations, including any directions later restricted to fixed volume. The offsets A_J₀ − Z_J₀/η are constants. Their overlap contrast need not vanish. The graph below proves that minimum cuts alone cannot rule out this assignment.

## One graph for all seven values

Add an exterior terminal O, take all six undirected edges between terminals and connect a fifth vertex to each terminal with equal weight h. Complementary terminal sets have equal boundary values, so A_O = A_GHI and A_GO = A_HI, and likewise by permutation. Define

    2h = A_GH + A_GI + A_HI − A_G − A_H − A_I − A_GHI,
    2w_ij = A_i + A_j − A_ij                  (distinct terminals i,j).

On a terminal set of size k the minimum costs the crossing w edges plus h times min(k,4−k), by placing the extra vertex on the cheaper side. Substitution gives ∑_{j≠i} w_ij + h = A_i. A pair therefore costs A_i + A_j − 2w_ij. Complements supply the triple. All seven values are realized exactly.

Choose baseline 4L for singles and the triple, 6L for pairs. All weights start at L. If the seven values change by at most ε each, every w changes by at most 3ε/2 and h by at most 7ε/2. Thus L > 7ε/2 suffices. The [exact check](test_hub_cuts.py) exhausts all 128 corners at L=4 and ε=1. The two sets of terms can also be used on BFA with a separate graph sharing O. This makes no prediction for extra mixed regions.

**Control.** In the unmarked [signed comparison](nested_screen.json), the six smaller values stay fixed. With L=1 and area unit ln(32/5)/(3η), the triple changes by δ=−ct for cycle slope c=−449/9408 on GHI or −701/9408 on BFA. The three w edges to O rise by δ/2 while h falls by δ/2. If the extra vertex must always stay outside, the triple instead costs six at every setting. More generally ordinary unions with only pairwise interfaces satisfy

    dA_GHI = dA_GH + dA_GI + dA_HI − dA_G − dA_H − dA_I.

Arbitrary constant offsets drop out. This [stronger geometric premise](NestedScreen.lean) still excludes a nonzero triple slope with all six smaller slopes zero. The minimum-cut construction escapes because the minimizing side of the extra vertex depends on the chosen region.

## 2b · An independent survey can decide the issue

For a differentiable survey of the same physical regions, measure dA and dV independently of Z. At each uniform region the necessary test is

    η dA = dZ on ker dV.

If all such tangent directions are realizable at fixed proper volume, this is equivalent on the admitted variation space to η dA − dZ = λ dV for some region-dependent λ. If dV vanishes identically the residual must vanish everywhere. Otherwise subtract a multiple of a direction with unit volume slope to reduce any direction to the kernel. With two measured directions i,j this requires η(Aᵢ′ Vⱼ′ − Aⱼ′ Vᵢ′) = Zᵢ′ Vⱼ′ − Zⱼ′ Vᵢ′. When both are volume preserving, compare slopes directly.

On the common signed drive, if both triples are volume preserving, the unmarked rule requires 449 A′_BFA = 701 A′_GHI. This cancels every fixed offset and a common gain. It is a test on derivatives, with finite-step and measurement errors to be supplied. An independently fixed η is still needed for absolute strength. Existence of positive cut weights supplies no proper volumes, identification of a rest ball or law for its response.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_hub_cuts"
~~~
