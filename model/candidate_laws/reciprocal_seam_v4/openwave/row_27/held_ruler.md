# Can the same spacetime ruler predict a held observer's clock?

**No, for this calibration.** On the six-holder survey, the ruler puts two successive events of observer 288 outside each other's causal cone. This uses four other observers as fixed references and omits 291, the partner at that contact. A second test on the central contact requires two time directions. Neither problem is cured by adding spatial dimensions.

[Interval calibration](interval_ruler.md) · [Checks](test_held_ruler.py) · [Two-letter comparison](history_bearing.md) · [Opposing sources](../row_26/past_price.md)

## 2a · Ask about different records without changing the schedule

Use the [survey reference](../row_26/survey_kernel.md) on 288–291–290–481–483–480 numbered 0…5. Level 4, `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the charges and exterior fixed. B serves 01,23,45. Count one continuing record at each holder. Use the ordinary common-basis match c on fresh copies, averaging four bases, and write p=1−2c.

Select a subset of B contacts. A selected holder answers **after** B, an unselected holder **before** B. For each pair ask only the two designated questions. On different contacts the early measurement commutes with the later measurement pulled back through B. Hence each pair probability is exactly the one computed by applying only the selected turns. The [test](test_held_ruler.py) checks the mixed comparison on all 81 colour columns of two contacts. There is no ordering of disjoint turns needed inside B. The experiment concerns a single set of local records, with each probability read on matched copies.

## 2b · Keep the parameters fixed

Carry over the calibrated spacelike interval rule d²=p+z and positive curvature K. The test covers |K−13.72075277|≤.00002 and |z+.013861693|≤.0000002 without fitting any held cut. Normalize de Sitter event vectors to squared norm one in an ambient space with one negative direction. For distinct events in a comparison set the supplied rule gives the Gram entry

    Gᵢⱼ = cos(√(K(pᵢⱼ+z))),        Gᵢᵢ = 1.

All tested angles are between zero and π. In 3+1 dimensions six such events have rank at most five. In any number of spatial dimensions no two combinations can span a negative definite plane.

* **After 23 alone or after 01 and 45.** In either case the combinations with coefficients (3,−2,1,1,−2,3) and (2,−3,2,−2,3,−2) have a negative definite two-by-two Gram matrix.
* **After 01 or 45 alone, or either with 23.** In all four cases G is invertible. The interval check gives ‖G⁻¹‖_F < 34. This already rejects 3+1 on each comparison in isolation.

### A clock test on one observer

Across the isolated 01 contact retain the very same records of 290,481,483,480. Let X and Y denote 288 before and after. Their mutual entry γ is **unknown**. Causal succession requires γ≥1. In unit-radius de Sitter coordinates a timelike geodesic of proper duration τ in the original units gives γ=cosh(√K τ), and null separation gives one. No rate or global clock origin is prescribed.

In order X,Y,290,481,483,480 use the combinations

    H = ( 0,0,−5,1,8,−10)
    J = (−9,4, 0,−2,2,−6).

The interval calculation at γ=1 gives H²<−1.82, J²<−1.72 and |H·J|<.02. Changing γ adds only −72(γ−1) to J². Even γ=.977 already forces a negative definite plane, and increasing γ only strengthens the contradiction. Thus **γ<.977** would be necessary on the ideal readings. This holds as well when the two other contacts have already been included, using the same four later records instead. Reflection checks 480 at contact 45. The Gram test is symmetric under interchanging X and Y.

### Resolution and the changed source

Conditional on the calibration box above, the rank and causal failures persist at **.0001 absolute error per match**. Each G entry moves by less than .00138 since |∂G/∂p|≤K/2. The six-by-six spectral error is at most five times that. For a combination pair u,v the error in its Gram entry is at most .00138 ‖u‖₁ ‖v‖₁. The test applies the latter bound before checking both negative planes, using γ=1 for the clock. This tolerance does not cover solving again for K,z from noisy data.

Repeat at count 2 on the two opposing arms t=±1/400. Both equal-time comparison tables are unchanged. After 23 alone the odd-rate slopes on 02,03,12,13 are (−,+,+,−) times 2/99. On 24,25,34,35 they are (+,−,−,+) times 2/99. The first group vanishes when 01 is included and the second when 45 is included. No mixed rate changes without 23. Thus the held comparisons detect the changed source. Each match moves by at most 1/39600, leaving .000074 additional measurement tolerance for the exclusions at fixed calibration.

The failure is specific to assigning **the same spacetime interval function** to these mixed-time records. It does not reject a spatial statistic restricted to a single cut. Clock calibration by [transmitted colours](reciprocal_echo.md), the [joint port ruler](joint_bend.md) and an independently reconstructed physical area are different questions. None of these comparisons shows a failure of causal order in the actual observer records.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_held_ruler"
~~~
