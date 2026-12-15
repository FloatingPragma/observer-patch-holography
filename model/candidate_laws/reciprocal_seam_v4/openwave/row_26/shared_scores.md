# Which reading do the two score regions share?

**Both can measure the same signed energy current across 290–481 from their own histories.** Each needs two stops around the A visit. Even with all the comparisons allowed by the [two score bands](score_algebra.md), a single stop offers no nonconstant shared observable. Among passive linear comparisons using both stops, the current is the only independent one invariant under a common rotation of the colours.

[Rank calculation](shared_scores.py) · [Matrix checks](test_shared_scores.py) · [Moving control](bend_action.md) · [Survey calibration](survey_kernel.md)

## 2a · Compare two histories

Use the Level 4 follow-up on 288–291–290–481–483–480, numbered 0 through 5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Hold the exterior and equal charges fixed. The two triples 123 and 432 count continuing records including waits. A serves 12 and 34. B serves 01, 23 and 45.

Take equivalent preparations stopped just before or after A. Intervene only at the chosen terminal stop. Compare the means of the ordered scores q₂ on 123 and q₃ on 432, using the active roles appropriate to each stop. A prime denotes the latter reading. By [energy balance](stress_balance.md), both outer contacts 12 and 34 carry zero energy current during A. Therefore

    ⟨q₂⟩ − ⟨q₂′⟩ = J₂₃ = ⟨q₃′⟩ − ⟨q₃⟩.

The four frequencies at scores 0, (3−√3)/2, (3+√3)/2 and 3 suffice. Absolute error ε on each nonzero frequency costs at most 12ε per inferred current. This is agreement in expectation across copies. Recording the initial score on a continuing copy could change its future.

* On the [pulse comparison](bend_action.md) at t=1 to 2 each side reports a change of **+1/2** in the signed current. The phase control gives zero. Errors below .01 per frequency keep the two contrast intervals separate, allowing 24ε per contrast.
* The [stationary reference](survey_kernel.md) has zero mean current. Requiring agreement on arbitrary inputs, including the moving controls, gives the classification below. At a fixed known reference many extra equalities of means could hold.
* On the product words 0000 and 0001 of holders 1234 the current is 0 and −1/2. The shared pair 23 has the same initial letters. The measured current uses the larger regions.

Here J denotes transfer of the ordered score. A one-site colour transport operator is a different reading. The rate of a clock or a proper duration does not follow from this identity.

## 1 · Why the pair cannot supply a single shared effect

A score band retains every matrix inside it. Write Sᵢⱼ for a swap, Pᵢⱼ=(I−Sᵢⱼ)/2, Uᵢⱼ=(I+iSᵢⱼ)/(1+i). On 123 with A next,

    C = P₁₂+P₂₃+P₁₃,   D = i(S₁₂S₂₃−S₂₃S₁₂)/2,   q = C+D.

B reverses D. Denote the four spectral projectors in increasing order by s,l,h,a. An observable surviving a sector partition commutes with each of its block projectors. Allow any partition separating l and h. That includes the threshold flag s+l used for the survey reference. If l and h instead share a whole block, the unrestricted comparisons between them conflict with the [calibration](score_algebra.md).

An operator belonging to both triples acts only on 23. Write it as X. In the left triple the block containing l has projector E=l+u s+v a for u,v in {0,1}. The partial trace over holder 1 has a scalar part plus

    (−2+5u−v) S₂₃ / 6.

The coefficient never vanishes. This follows from the symmetric and alternating sums of permutations and l=(I−s−a)/2−D/√3. Thus X commutes with S₂₃. Conjugating E by this swap and subtracting also forces commutation with D. Contracting D against any matrix Y on holder 1 gives, up to sign, i(Y₂−Y₃)S₂₃/2. Consequently X commutes with all differences Y₂−Y₃. Their commutators supply all traceless sums because the traceless matrices are spanned by commutators. X then commutes with both full single-holder algebras, and is scalar.

**One stop on each side, separated by one visit.** Across A conjugate the initial left comparison forward through U₁₂ only and the final right comparison back through U₃₄ only. The two must now agree on 23. In the left projector D becomes P₂₃−P₁₃. The partial-trace coefficient above increases by √3/2, still nonzero. Subtracting the conjugate under S₂₃ now gives a multiple of S₁₂−S₁₃. This again supplies all differences. Reflection covers the reversed comparison.

Across B a terminal right effect reaching back must omit 5, while only U₄₅ can involve 5. This requires it to omit 4 before pulling back as well. Indeed conjugating all one-site matrices on 5 by the partial swap and tracing out 5 gives half the corresponding traceless matrices on 4. Commutation with them forces identity on 4. The terminal effect is then supported on 23 and hence scalar. The mirror statement holds for the other side. Even two stops per side around **B** give only constants, since each terminal term is alone in reaching its outermost site.

## The complete two-stop result for A

For the threshold flag s+l the space of common **linear** history readings has dimension ten. The constant and J₂₃ account for two. The other eight depend on a colour frame. Allow independent measurements on fresh copies inside the retained bands, including interference within each band. This is a larger menu than four frequencies alone.

Here is an explicit construction. Choose a traceless Hermitian colour matrix Y. In the local order of either triple write x,y,z for its actions on the first, second and third slots, S,T,V for swaps of slots 12,23,13 and r=√3. Form

    H± = (8+2r)x + (4+2r)y + (6+2r)z + (x−z)ST + (z−y)TS
         ± i[(1+r)(y−x)S + (1+2r)(z−y)T + (x−z)V].

Subtract the final H− mean from the initial H+ mean on 123. On 432 take the opposite difference. The [exact check](test_shared_scores.py) verifies band commutation, Hermiticity and equality of the two inferred means on all four-holder inputs. It separates the rational and √3 coefficients for every elementary matrix Y. For diagonal Y the product word iiik on 1234 gives (3+√3)(Yᵢᵢ−Yₖₖ). A common rotation diagonalizes any Hermitian Y. These eight comparisons are therefore independent. Averaging over common rotations removes them. Neither the constant nor J₂₃ changes under those rotations.

**No further linear reading.** Each band algebra has dimension 18²+9²=405. Embed the left operators before A and pull back the after-A operators through U₁₂U₃₄. Their span has dimension at most 809 since identity occurs twice. So does the reflected span. The combined span has dimension at least 1608. To verify the lower bound, apply (X+RXR)/2 to every triple matrix unit, where

    R = 2(s+l)−I = [S+T+V ∓ i√3(ST−TS)]/3

with the minus sign before A. Reduce the resulting four-holder matrix entries modulo 97 with i=22 and √3=10. A nonzero minor there is nonzero before reduction. Split the calculation by row minus column colour counts. Common relabellings and taking adjoints preserve the ranks over the original field.

| Count difference | Multiplicity | Rank lower bound |
|---|---:|---:|
| (0,0,0) | 1 | 198 |
| (1,0,−1) | 6 | 127 |
| (1,1,−2) | 6 | 52 |
| (2,0,−2) | 6 | 36 |
| (2,1,−3) | 12 | 8 |
| (3,0,−3) | 6 | 4 |

The intersection thus has dimension at most 2·809−1608=10. The exhibited readings attain the bound. The pair sign P₂₃ is invariant and reflection-even, so it cannot be recovered by this menu. Nor can any nonconstant initial observable supported just on 23. The invariant current and colour readings both distinguish words differing only at 4, and averaging over common rotations separates the invariant part. Active changes of the preparation, shared interventions, other detector algebras and longer histories require separate tests.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_shared_scores"
~~~
