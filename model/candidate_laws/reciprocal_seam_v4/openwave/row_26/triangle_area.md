# Can a common signed port ruler distinguish the two central triangles?

**2a · Observer comparison.** On the [Level 4 guide](six_radii.md),
291–290–481 and 290–481–483 give **equal triangle areas** under this
proposed ruler. Each is 1/√5 in squared response units. A common change
of calibration preserves equality. The comparison cannot decide a
difference of physical boundary responses between these triples.

The signed port ruler was suggested by the parallel spatial reconstruction
work. Here the [test](test_triangle_area.py) uses only the deposited
[guide record](six_radii.json), [Level 4 registration](../../../reciprocal_seam/runs/manifest.json)
and [booked colour service](../../CHARTS.md). Release
`20261203-electric-seams-v1`, seed 2026120113, Level 4 manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The test verifies the deposit index and archive hashes against the guide.

## 1 · Which reports enter the comparison?

Order the holders 288, 291, 290, 481, 483, 480. For each successive
link read its outgoing port and the incoming port at the other holder.
Checking both enrolments and the reciprocal priorities gives

    link       288→291   291→290   290→481   481→483   483→480
    ports       (1,2)     (1,2)     (0,3)     (2,1)     (2,0)
    priority      22        21        24         1         2

On calibration copies prepare the positive colour projector Pₘ at
setting m. Compare the pass frequencies at p and its antipode on
equivalent trials. In the common colour chart the latter projector is
the complex conjugate of Pₚ. Use their signed difference

    Gₘₚ = tr Pₘ (Pₚ − conjugate(Pₚ)) = nₘ · nₚ.

The last equality follows by inserting the [colour block](../../../reciprocal_seam/particles/standard_model/gauge_mass_constraints.py)
Pₚ=(I−nₚnₚᵀ−i[nₚ]×)/2. For ports 0 through 3 the test checks n₃=−n₀,
n₂=−n₁ and n₀·n₁=1/√5 from those projector probabilities. A directed
link (p,q) contributes d(p,q)=(n[p]−n[q])/2 in this calibration. Sign and
normalization are checked separately below. This calculation presumes
aligned endpoint settings and equivalent preparations. The archive
supplies the links. The pass frequencies are predictions for supplied
filters. No elapsed time or unperturbed colour transmission between the
six occupied holders is inferred.

## 2b · Exact limitation and controls

Let a=d(1,2) and b=d(0,3). The three central directed increments are
a,b,−a. In **any** common port calibration with d(q,p)=−d(p,q), their
two oriented triangle areas are identical because

    a ∧ b / 2 = b ∧ (−a) / 2.

Even a different anisotropic linear ruler in each preparation preserves
this identity when applied throughout the guide on that preparation.
Equality therefore holds also for differences and derivatives of these
areas. With the stated filters the squared area is
(1−(1/√5)²)/4=1/5. The entire chain spans two response directions.

* The adjacent control 481–483–480 gives half the central area. Its
  increments are −n₁ and (−n₁−n₀)/2. The first three holders give zero.
* If 483 alone exchanges the two filter labels on its incoming report
  from 481, the corresponding increment becomes (n₂+n₁)/2=0. The
  second central area vanishes while the first is unchanged. This
  violates common calibration and tests sensitivity to a polarity error.

The matrix checks use absolute tolerance 2×10⁻¹³ on calculated values.
A real comparison would need independently bounded calibration errors.
The equality is structural on the stated ruler. It leaves open a spatially
varying response, a transverse survey, or a separately measured boundary
at fixed proper volume. A triangle of three response positions has no
established correspondence to the boundary of a physical region.

From the research root run

```sh
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_triangle_area.py
```
