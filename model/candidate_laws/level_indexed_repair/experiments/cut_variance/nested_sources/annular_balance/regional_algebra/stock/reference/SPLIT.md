# Does revealing a bystander's grant change an earlier area reading?

On bounded Level 202 opening 1502, observer 0 pays 3 at credit 1919 and receives from 5 at 1920 on two preparations. Observer 4 later distinguishes them: its closing receipt from 13 is at credit 1901 when 6 was unfunded and 1902 when 6 was funded, after its opening receipt at 1900. Both runs used donor 0 with 4 and 9 unfunded. When 3 is the donor, 0 can already distinguish the grant at 6. These are readings from the [two sequential detectors](../inside/README.md).

At cut 3, vary the probability $p$ of donor 3 about $1/2$. Keep the allowed backgrounds equiprobable within each donor arm. For each distinct interior book, count the distinct exterior answers compatible with it. The counts below come from the original journals. The separately delivered answers at 0 and 4 distinguish every enrolled joint preparation.

| Histories counted | Exterior completions per interior book, donor 0 | Donor 3 | Interior entropy slope $s=dS/dp$ |
|---|---|---|---:|
| All sixteen | 4, 4 | 2, 2, 2, 2 | $\ln 2$ |
| Eight with 6 unfunded | 2, 2 | 2, 2 | 0 |
| Eight with 6 funded | 2, 2 | 2, 2 | 0 |

Donor 3 lets the interior learn one more bit about 6. Disclosing that bit when sorting the runs removes this contribution. In general the full slope minus the mean of the two conditional slopes equals the difference between donors in how much the interior learns about the disclosed flag (the conditional mutual information within each donor arm).

**What a single-run area instrument must do.** Fix the physical preparation, its geometry survey, and the instrument's calibration. Let $a_F,a_0,a_1$ be the donor slopes of its mean reading over the full and two restricted menus. If its conditional response on each actual history is unchanged when someone later selects a subset of runs, then $2a_F=a_0+a_1$. This holds for every response distribution, including a stochastic detector whose result also depends on exterior records. An exact balance $s_m+\eta_m a_m=0$ at fixed proper volume on all three menus, with finite positive $\eta_m$, would require $a_0=a_1=0$ and $a_F\ne0$. With one gain, at least one absolute balance error is $\ln2/2$ or larger. More generally, if $|s_m+\eta_m a_m|\le e_m$, then
$$\ln2\le e_F+\frac{\eta_F}{2}\left(\frac{e_0}{\eta_0}+\frac{e_1}{\eta_1}\right).$$

For a corrected survey $a_m-\kappa_m v_m$ with volume slope $v_m$, the same test holds for a common $\kappa$ or matched proper volume in each restricted menu. Otherwise add $\eta_F\sum_{j=0,1}|\kappa_j-\kappa_F|\,|v_j|/2$ to the error allowance. The data give no independent values for these coefficients or volumes.

**Which premise this tests.** Each menu attains its own counted entropy ceiling. Calling every such ceiling a physical equilibrium for the same instrument is an extra assumption. The repair law can select a particular physical preparation or a reference informed by a prior message. To distinguish those possibilities, have the observers record the same independently calibrated area and volume before receiving the grant flag. Compare the three means from those sealed readings, then repeat with the reference choice actually communicated before the survey. Relabelling an existing archive makes no physical intervention. The current records establish the incompatibility above and leave the independent geometric response open.

The [reader](split.py) checks all twenty openings at three cuts, splitting separately on 9, 4 and 6. Thirteen of 180 splits violate averaging for the entropy slope; eleven have two zero conditional slopes. Fixing all three background grants gives zero donor slope in each of the eight submenus at every cut, while nine of 60 full-menu slopes are nonzero. The test also checks averaging for each of the sixteen individual joint 0/4 answers. Run `python3 -ISB split.py` here. The underlying native control replays 48 interior windows and 16 subsequent exterior surveys with `python3 -IB acquire.py` in [inside](../inside/README.md).
