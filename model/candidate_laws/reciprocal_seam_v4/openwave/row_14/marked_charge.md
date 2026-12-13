# Can an unread record erase the charge profile?

**Yes, even with the launch and the first visit unchanged.** In this changed-rule control, after each complete visit including the first, copy each holder's charge and vacancy bit to a fresh register which never interacts again. Keep every result. Leave the colour directions unresolved. The [registered release](mobile_charge.md) has no such marks. This intervention tests coherence between different visible layouts. The registered rule stays unchanged.

[Readings](marked_charge.json) · [Calculation](marked_charge.py) · [Tests](test_marked_charge.py) · [Unmarked readings](mobile_charge.json)

Use the same N and P low pairs, left companion 1557806145 and ten holders from 1557806147 to 1557806862. This is a simulated follow-up on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Repeat A (6,2), B (7,1,5), C (4,8,0), D (3) with waits on each holder's continuing count. Use the same cuts including P's fixed −3 on the left. Each terminal copy reports occupancy and both fluxes. Sum right minus left divided by three at distance r from the fifth occupied seat. No tag, angle or marked history enters this mean.

| Count | What changes in the shell means, in e |
|---:|---|
| 0 and 1 | The four probes agree with the unmarked records at every radius. The first unread copy cannot change a simultaneous layout reading. |
| 4 | N centre below .054 and two-link shell above −.197. Without marks the centre exceeds .081 and that shell is below −.291. For either N or P at the **same input**, marking reduces the five-link mean by more than .009. |
| 40 | N centre below −.0005, two-link shell above −.0033. P two-link shell above .194, while the unmarked P shell stays below .171. |
| 400 | All six N means within .00011 of zero. All six P means within .00011 of the respective uniform limits. |

The [two-line reconstruction](mobile_charge.md#verification-of-the-finite-comparison) applies separately to each launch, including mixtures. For the matched five-link contrast subtract the four scores before reconstructing the operator. The tests check positive minors on integers in billionths, allowing .0001 e error per reconstructed operator and twice this for the difference. The count-40 unmarked comparison uses invariance of the full span under complete sweeps. These are simulated expectations under calibrated preparations, with cuts and times chosen in development. A single trial cannot establish them.

## Why all visible memory eventually disappears

After the first mark the input to the next visit is a mixture over 2,520 layouts, with arbitrary colour information within each. For a contact that can change layout let F and F′ be its two possible electric readings. The probability to exchange starting at either end is

    g = π/4,    d = (F²−F′²)/216,    w = √(g²+d²),
    p = (g sin(w)/w)².

This follows by exponentiating the two-by-two contact after subtracting its scalar diagonal mean. Different labels can include an upper beside a vacancy, with d = 0. Equal labels keep the layout with certainty. For two colours the visit can rotate the colour data unitarily. A matching acts on disjoint links and each exchange changes only its own cut. Thus any visible output fixes all the layout-changing choices from a given input. Each block from one layout to another has adjoint times itself equal to its scalar transition probability times identity on the five colour directions. The [block test](test_marked_charge.py) checks every nonzero block against this product law for each visit on both guides.

Each two-layout step is symmetric and doubly stochastic, with both moves and stays strictly possible. Every full sweep permits a stay and every single adjacent interchange by staying on the other links. These interchanges connect all layouts. The finite irreducible aperiodic sweep therefore converges to the unique uniform distribution, and every intermediate visit preserves it. This concerns the layout distribution only.

For each of ten equiprobable vacancies, every occupied seat has mean charge Q/9, where Q is the mobile total. Mean occupied counts by radius are (1, 1.8, 1.8, 1.8, 1.8, .8). Multiply by Q/9 to recover the limits above. The [mixed comparison](mobile_review.md) already starts at these means. Here the **same coherent low preparations** approach them only after the added records.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.marked_charge"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_marked_charge"
~~~
