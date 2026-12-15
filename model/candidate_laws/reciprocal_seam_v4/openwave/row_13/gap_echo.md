# Two opposite displacements with the work returned

**The N and P releases give opposite signs on a single arm detector, with every attempt counted.** Both work stores return to their original rungs. A retained record of the intermediate payment erases the signed reading. An equal phase exposure of guide and store erases it too.

[Predictions](gap_echo.json) · [Calculation](gap_echo.py) · [Checks](test_gap_echo.py)

## 2a · What the arm records

Use the [same releases and work calibration](gap_gradient.md) at the E stop after twelve continuing records, with no earlier copy. Observer 1557804352 compares the arm readings with the two gap reports of 1557804672 and 1557806848 on the restored slots. These are simulated follow-ups on the same Level 202 path and manifest. The interferometer is supplied.

1. Spread by ten as before, with a common sharp store for that stroke. Prepare a degenerate two-arm control in an equal positive superposition. In arm zero translate the middle block nine slots left. In arm one translate it nine right. Pay for either from the **same** second sharp store initially at rung 243 of 0…486, one rung worth 1/108 radian per continuing record. Leave no copy of the arm or the work.
2. On rung r apply the phase exp(−iθr) to the second store alone. Undo the translations and spread with their exact inverses. Record X or Y of the arm on fresh trials. Calibrate the phase per rung independently on neighbouring levels against a supplied reference. Balance the other phases with a zero-phase run.
3. On the tagged trials compare the middle triple as in the [two-stroke test](gap_gradient.md), requiring the weak member at slot 450 on return. The middle position, weak member and colour comparison agree between first and last minority orders. Sort **after** return. Separately retain all attempts for the unconditioned test below.

At the spread stop the three-slot block is at 439…441 with at least nine empty slots on either side **even on failed layouts**. At twelve the nine stocks all lie in 444…455. Spreading moves 444…447 to 424…427 and rotates 448 to 451. The two translated prices therefore differ from the spread price by −9g and +9g rungs, where g is the left squared cut minus the right squared cut of the middle block. This also holds for an incomplete block. The [test](test_gap_echo.py) checks all 220 nine-place layouts times 252 orders on each inventory, including a superset of the reachable cases. It finds |g| ≤ 27. The second store fits both displacements without clipping.

The two intermediate rungs are 243+9g and 243−9g. The terminal arm reading at given g is

    ⟨X⟩ + i ⟨Y⟩ = exp(i 18θg).

Both stock positions and store rungs return for every input. Relative phases can change and the arm can stay correlated with the charge order. The joint charge and ordered even tests commute with g, so no assumption of an earlier definite order is needed. At θ = π/216 the prediction by minority order is

| Guide | First | Middle | Last |
|---|---:|---:|---:|
| N | (1+i)/√2 | 1 | (1−i)/√2 |
| P | −1 | (1−i)/√2 | 1 |

In particular P first and last leave opposite **certain** X answers. The [earlier joint rate bounds](gap_gradient.md) apply to the rare sorted events. These phases distinguish the exterior orders at fixed middle preparation. The arm alone need not identify every possible charge pattern.

## An unconditional sign test

On matched copies take three Y means at θ = 1/720, 2/720 and 3/720. Form C = (45Y₁ − 9Y₂ + Y₃)/30. For x=g/40 this weights each g by f(x) = (45 sin x − 9 sin 2x + sin 3x)/30. Since

    1 − f′(x) = (2/5)(1 − cos x)³,

integration gives |f(x)−x| ≤ |x|⁷/140 ≤ .00045604. Distinct restored words are orthogonal. Thus the bound survives every mixture and coherent input. The mean price for the rightward stroke in radians per record is ⟨g⟩/12. The [four input comparisons](gap_gradient.json), including their numerical allowance, imply

    |C − .3 × mean rightward price| ≤ .00045604
    N    −.05788 ≤ C ≤ −.02366
    P     .00221 ≤ C ≤  .02736.

Total absolute error below .001 on each measured Y mean costs less than .00184 on C and retains both signs. This is a requirement including preparation, alignment, drift and readout. It is separate from resolving the rare tagged events. The sign test alone cannot attribute the signal to successful openings.

## Apparatus controls and scope

Copying the intermediate meter rung to a retained register removes the arm interference whenever g differs from zero. At g=0 the arm remains positive X. Hence all three Y means vanish. Giving the guide and the second meter **equal** phase per price unit instead gives positive X on every trial because their total price is independent of the arm. A differential phase control is essential. Waiting under the combined conserved price cannot supply the signal. Removing electric prices also gives positive X on this interval.

This tests reversible conditional work and a way to compare it with a coherent detector. It extracts no net work in the cycle. The arm, phase reference, remote permutations and control of the stop are supplied. No free recoil, mass scale or minimum price for dissociation follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.gap_echo"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_gap_echo"
~~~
