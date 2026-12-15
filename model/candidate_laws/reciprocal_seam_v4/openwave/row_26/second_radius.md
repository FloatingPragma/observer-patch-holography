# A second radius tests the direction of the spread

**The first surveyed position beyond the unit ball of 290 gives a discriminating prediction.** With vertical spread, a passing pulse gives the same entropy slope on arrival at 291 and at 481. Tilting the spread inside the same survey hull changes that difference by more than .00642 nats per unit admixture. The existing unit-ball instrument at 290 misses both readings. There is no measured larger-ball entropy yet.

[Interval and pulse checks](test_second_radius.py) · [Unit-ball assignment](survey_kernel.md) · [Moving contrast](moving_source.md)

## 2a · Which records to compare

Use the [Level 4 chart](../row_27/folded_guide.md), release `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Number 288–291–290–481–483–480 from 0 to 5. Take the survey reference
with fixed charges and exterior. On fresh copies compare entropy derivatives
toward the two moving launches, plus less minus. B serves 01,23,45 then
A serves 12,34. Count continuing records including waits from release. At
counts 0,1,2 the entire score increment of 1/2 lies at 291,290,481 respectively.

Select two radii before interpreting any entropy. Among all 5,113 locations,
the nearest other location to 290 is 5054. The nearest strictly beyond
the two unit bridges is 384. The chart distances give the first and last
rows below. The holder names define the radii only. No reply from either
of these two rim holders is assumed.

## 2b · Two profiles with the same unit readings

Retain the proposed leading flat kernel, one chart unit of travel per visit,
π/8 of energy per score unit and the [same preparation](survey_kernel.md).
For displacement d from 290 to the occupied holder and translated offset X
the predicted derivative difference is

    π²/(16 r) E[(r²−|d+X|²)₊].

Use the vertical proposal X=(0,0,z) at the two heights L,U. For a control
choose t=3/20 and the chart lengths a,b. Put

    X = (−tbz,taz,z),   z₋ = −.316,   z₊ = LU/[(1+t²)z₋] ≈ .06238333.

For either pair of heights give the lower height the probability
z₊/(z₊−z₋). This centres both profiles with E|X|²=−LU. The interval check
writes each tilted point at each of the six holders as a convex combination
of that holder and the three vertices of the corresponding survey face.
Every noncentral contribution still vanishes at unit radius on both
central balls. The tilted control matches the second moment while dropping the supplied
rule of maximum spread on the normal. The vertical extremum theorem
concerns its specified line.

| Rim at 290 | Profile | Count 0 | Count 1 | Count 2 |
|---|---|---:|---:|---:|
| 5054, r ≈ .28241860 | Vertical | 0 | .13858534 | 0 |
| 5054 | Tilted | 0 | .13822991 | 0 |
| Unit | Either | 0 | .60441662 | 0 |
| 384, r ≈ 1.01869588 | Vertical | .01713047 | .61617738 | .01713047 |
| 384 | Tilted | .01064801 | .61617738 | .01707337 |

At the outer rim compare **count 2 minus count 0**. The vertical prediction
vanishes by equal horizontal distance. The tilted prediction exceeds .00642.
An absolute error below .0016 per slope, including kernel and calibration
errors, keeps the two intervals disjoint. This bound concerns derivatives,
not individual frequencies. No measured proper radius follows from a
coordinate distance alone.

## Which additional register would matter?

**Outer rim.** The 123 colour marginal is identical on the two launches
at counts 0 and 2. At release, even keeping all guide colours except 288
loses every difference. In the [launch formula](bend_action.md) every
cross term connects the marker at 288 with one elsewhere. A terminal
instrument using only the other five colours therefore predicts zero at
count 0. On separate copies compare 288 and 290 in one uniformly shared
choice of four bases. The odd rate rises by 1/4, so the match probability
falls by 1/8. This detects the missing comparison. It does not identify
which larger region should use it or with what weight. Earlier records
and ancillary systems correlated with the launch are outside this exclusion.

**Inner rim.** Even keeping some coherent comparisons within 123 cannot
by itself supply the smaller coefficient for arbitrary input changes.
For either profile only the central score contributes. Write the required
entropy derivative as κ δ⟨q⟩, with κ twice the count 1 entry. Then
0 < κ < β, where β is the unit calibration. Consider a unital observable
subalgebra of the triple with its inherited matrix trace. Denote the
trace-preserving projection of the reference onto this algebra by σ.
The reference is faithful and arbitrary small variations are available
on the triple using the uniform reserve. Its entropy derivative on those
variations requires

    −log σ = κ q + constant.

Indeed the left side lies in the algebra, so projecting the variations
does not change their trace pairing with it. Thus q and all its sector
projections belong to the algebra. Their four probabilities must be the
original Gibbs probabilities, with their original ranks. Taking any ratio
of per-label weights forces κ=β.

A deterministic grouping of the 27 classical labels also fails. Unequal
scores cannot share a bin when κ is positive. Each bin at score q would
need multiplicity proportional to exp[(β−κ)q], strictly increasing despite
only one label at the highest score. A separate stochastic detector can
keep the unit reading with probability κ/β and otherwise write a fixed
skip flag. Its entropy derivative has exactly that gain, by construction.
A physical test needs an independently calibrated regional comparison.
The score data and exchange law alone leave both profiles possible.

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_second_radius.py
~~~
