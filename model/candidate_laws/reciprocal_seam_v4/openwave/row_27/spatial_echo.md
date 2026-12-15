# Can the observers separate spatial comparisons from transmission?

**Yes as a finite description, with two incompatible curvature signs.** Using the fifteen equal-stop comparisons alone gives both a spherical and a hyperbolic three-dimensional construction. A direction test distinguishes them. Neither accounts for the first arrivals as unrestricted direct flights. A timing rule with contact appointments accounts for those arrivals, and the strength of a two-contact transmission reads the ordered source independently of the equal-stop table.

[Checks](test_spatial_echo.py) · [Survey reference](../row_26/survey_kernel.md) · [Simultaneous comparison data](interval_ruler.json) · [Why other ages matter](order_ruler.md)

## 2a · Keep the age labels

Use Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On the six equal-charge holders 288–291–290–481–483–480 numbered 0…5, serve B on 01,23,45 and A on 12,34 alternately with fixed exterior. These are follow-ups with prescribed preparations, alignments and matched local counts including waits. They need no time origin outside this experiment.

On each copy compare two letters at the same release count in a common uniform choice of four bases. Take p=1−2 Pr(match). Use only these comparisons as possible spatial data. The prepared reference repeats this table across visits by the [simple-mode symmetry](interval_ruler.md). The [opposing arms](../row_26/past_price.md) give exactly the same table at each stop 0 through 3. Early and late reports within a pair are kept as separate transport comparisons.

## 2b · Two intrinsic spatial constructions

Try squared spatial lengths d²=p+z on distinct pairs, with one common unit. Take the shortest geodesic on a three-dimensional space of constant curvature K. This is a calibration fitted to these data. The following boxes contain solutions for **all fifteen pairs**.

| Space | K centre | z centre | Predicted bearing cosine at 291 |
|---|---:|---:|---:|
| Sphere | 11.651236260786689 | −.01151927418217824 | −.23624 |
| Hyperbolic | −10.196957906491106 | .030881046917604876 | +.30530 |

Half widths are .00001 in K, .0000001 in z. Bearing errors from these boxes are below .0001. These are arithmetic enclosures of calibrated solutions, without any claim of measured precision or a global count of branches.

To check existence form G with diagonal 1 and entries cos(√K d) or cosh(√(−K) d) respectively. Reflection about the middle link preserves the input by simplicity of each mode and commutation with reflection. On the two reflection sectors take three-by-three matrices Gᵢⱼ±Gᵢ,₅₋ⱼ for i,j=0,1,2. Require both final Schur complements to vanish. The [interval test](test_spatial_echo.py) uses the [same contraction method](interval_ruler.md) on these two residuals. With the inverse midpoint Jacobian held fixed, the iteration maps each box into itself with scaled row sums below 1/2. On the sphere the first two leading minors in each block are positive. On the hyperbolic branch their signs are +,− in the even block and −,+ in the odd block. Thus the ranks and signs of G are four positive directions on the sphere and one positive and three negative directions in the hyperboloid convention. Every hyperboloid pair has product above one, placing all sites on the same sheet. The hyperbolic ambient sign does **not** give an elapsed time.

**Angle check.** Project 288 and 290 onto the tangent space at 291 and normalize. The cosine is

    sign(K) (G₀₂−G₀₁ G₁₂) / √[(1−G₀₁²)(1−G₁₂²)].

One independent comparison of acute versus obtuse would distinguish these constructions. Taking the [aligned pilot reports](joint_bend.md) themselves as intrinsic short-geodesic bearings would give −1 here, since the first two steps use the same direction. That additional hypothesis rejects both calibrations.

## 2a · A travelling tag reads the ordered score

On a fresh copy replace the sender's colour by a uniform choice among the twelve basis rays. Test that same ray on the receiver's first eligible records, one terminal stop per copy. Average all trials. The pass before influence is 1/3. One active crossing gives 2/3. Across two consecutive contacts i→j→k the first pass is

    M = 5/12 + p̃ⱼₖ/4.

Here p̃ is the odd rate on j,k after the independent first turn of k or its wait, **without the tag acting on j**. Equivalently read j before the visit and k after on a matched copy. To see this, commute k's first contact in front of i,j. No trailing operation away from k changes its answer. For input letters a,b on j,k and tag v, the amplitude after projecting k onto v is

    [⟨v|b⟩ (|v,a⟩ + i|a,v⟩) + i⟨v|a⟩ |v,b⟩ − |a,b⟩] / (2i).

Using the two ray averages E[Pᵥ]=I/3 and E[Pᵥ⊗Pᵥ]=(I+swap)/12 gives the effect 5I/12+P₋/4. The test sums it on all nine columns. This works with arbitrary initial correlations and spectators because replacement is independent of the remaining holders.

At a central receiver k take its active price pₐ from the simultaneous comparison and let the signal come through its initially inactive neighbour. The [ordered score](../row_26/past_price.md) is qₖ=pₐ+2p̃, so

    qₖ = pₐ + 8(M−5/12).

The sender is outside the original three-holder comparison. The new tag leaves that initial triple's marginal intact. An error ε in each raw pass and same-letter probability costs at most 10ε on q. This is a second detector using a deliberate intervention.

| Count before launch | 290 receives from | 481 receives from | Pass slopes per t at 290,481 |
|---|---|---|---|
| 1, A | 483 | 291 | −1/198, +1/198 |
| 2, B | 288 | 480 | +1/198, −1/198 |

These readings on the opposing arms change even though **all fifteen spatial inputs are fixed**. At either target the two t=±1/400 arms differ by 1/39600 in pass probability. Error below 1/79200 per arm resolves this difference. No such change occurs at the first one-contact pass.

## 2b · Test a timing rule without fitting a speed

Use first appointments in each direction, starting 0→2 on B, 2→0 on A, and 2↔3 on B. On 02 the first tag response takes two records in both directions, by locality and M≥5/12. On 23 it takes one. Absolute error below 1/24 per probability separates the earliest two-step response from the blind level. Yet p₀₂<.117 and p₂₃>.1309. The ordering survives .003 error per spatial match. Both proposed spatial calibrations make 02 **shorter**.

Suppose each tag travels directly at one speed along the inferred shortest path, with identical fixed latency. Suppose reception is recorded at the first eligible clock bin every count, with common duration T and arbitrary fixed offsets δᵢ. For an arrival in n records,

    (n−1)T + δⱼ−δᵢ < dᵢⱼ/speed + latency ≤ nT + δⱼ−δᵢ.

Averaging both directions puts 02 strictly above T and 23 at most T. Thus the direct rule fails for any common increasing spatial conversion of p.

**A compatible assignment.** Give each count duration .41 in the chosen units and speed one. Every individual link in both constructions is shorter than .41. Permit passage only along the active contacts and require the next contact to wait for its own appointment. Each step can then finish inside one record. The same assignment permits the [five-link first arrival](history_bearing.md). It supplies a schedule and waiting time, so those arrivals cannot select either sign of curvature or establish a physical speed. A spatial ruler for the gravity comparison still needs independent bearings, clocks, a volume calibration and a response to the measured source.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_spatial_echo"
~~~
