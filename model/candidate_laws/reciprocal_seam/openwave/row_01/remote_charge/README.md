# Can distant listeners tell whether one charge split in two?

Two Level 202 listeners recorded different signals after two updates. One recorded a small negative change. The other recorded zero. The geometry makes each signal exactly **one eighty-first** of what a different empty station received when a double split. One station received the entire charge, the other zero. A half-charge delivery to both stations would have given the same negative signal at both listeners. [Exact readings](readings.json) · [Design](DESIGN.md) · [Finite proof](TwoListeners.lean)

This conclusion compares two separate births under a shared rule. Each double gives one product of each of two kinds. The rule that generates the source includes the electrical response of each kind. The reconstruction can test that rule without knowing the responses. It cannot explain why the rule has those values.

## Two readings identify the pair

The observers use [Reciprocal Seam](../../../SPEC.md#electric-seams), release `20261203-electric-seams-v1`, seed 2026120202, radius 3,000. Each listener compares a signed record with the opposite copy at its peer. Receipts identify six conversions on the aperture by the initial loads, two beside zero. At each conversion use the sign of the former vacancy. The two listeners can infer **any real value** of the following two transfers from update 2 alone.

| Listener → peer | Recorded change in raw units | Former vacancy ← double | Inferred transfer |
| --- | ---: | --- | ---: |
| 1597173408 → 1597173411 | −3/81 | 1597173417 ← 1597173422 | −3 |
| 1597173328 → 1597173456 | 0 | 1597173587 ← 1597173584 | 0 |

No other conversion contributes to either reading at that update. The [decoder](recover.py) uses the two directed seams, reciprocal load receipts, declared face geometry, blank starting magnetic records and the fact that only strict services can change an initially blank electric record. No input to this inverse assigns a charge to a material label. The tick orders field updates and gives no physical duration. An instrument unit corresponds to $e/3$ on the published calibration.

Let $u$ and $l$ be the unknown responses of the two products relative to a vacancy. Their common additive parent response is $d=u+l$. Each vacancy receives one product. Two different readings exhaust the pair. Hence $\{u,l\}=\{-3,0\}$, with labels interchangeable, and $d=-3$. This fixes **one nonzero product in units of the parent**, independently of a common gain. Equal halves would require $u=l$. The two different readings alone exclude equality even after adding any common offset to both products. The exact zero is needed for the stronger whole-unit reading. A single reading cannot identify both unknowns. [Two readings and whole transfer](TwoListeners.lean)

On a single such birth, the two sharp outcomes each have probability ½ under the registered material and electric columns. At every subsequent completed primary contact a single has contrast less than two with every possible peer. It returns unchanged. A full stock exchange permutes the two contributions. In the absence of other source changes, a disjoint pair of regions therefore reads either zero or the parent contribution in each, with at least one zero. This statement uses measured changes relative to unchanged spectators, or balanced absolute cuts with those spectators accounted for. Free face updates change no sum around a region since each face enters and leaves every visited owner once. These facts give the hypotheses of `disjoint_rims`. A driven turn that changes a product needs its own charge budget. [Closed cuts and controls](../CHARGE_SECTOR.md) · [Proof](TwoListeners.lean)

## Four transfers without assuming an alphabet

The [archive window](../../experiments/native_record_provenance/windows.json) contains 193 enrolled seams and 27 directed hexagons. For the face boundary matrix $C$, write $x_t=9^t E_t$ for the signed readings with denominators removed. Eliminating the intermediate magnetic record gives

$$
x_1=(9I-CC^T)x_0, \qquad
x_{t+1}=(18I-CC^T)x_t-81x_{t-1}.
$$

Propagate one unit impulse from each strict seam in turn. Use the first four linearly independent receiver rows in update order. For transfers $a,b,c,d'$ from vacancies at offsets 1597173417, 1597173462, 1597173474 and 1597173587, the selected numerators give

$$
\begin{pmatrix}
1&0&0&0\\
0&0&0&1\\
526&1&0&-46\\
-2580111&454228&6&-1101715
\end{pmatrix}
\begin{pmatrix}a\\b\\c\\d'\end{pmatrix}
=\begin{pmatrix}-3\\0\\-1581\\6377631\end{pmatrix}.
$$

The last two measurements are the first listener's updates 4 and 8. The determinant is 6. The unique answer is $(-3,-3,-3,0)$. All 22 other readings through update 12 match. This reproduces the [binary decoder](../../experiments/native_record_provenance/README.md) while allowing arbitrary signed amplitudes. Local electric comparisons agree at both ends of each resolved seam. These are retrospective checks of a single simulation record. The [occupied receiver comparison](../../experiments/occupied_receivers/README.md) identifies the same two responses from different transfers on a larger aperture.

The simulation uses exact rationals. With absolute error at most $\epsilon$ per selected listener record before scaling, the inversion amplifies that bound by factors $81$, $52893$, $8062759467/2$ and $81$ respectively. The early two estimates have disjoint intervals when $\epsilon < 1/54$ in raw units. A measurement with finite error can bound a small charge around zero. Exact neutrality uses the exact record here. The late estimate for the third source is particularly sensitive to rounding. Using a [64-update record](../../experiments/occupied_receivers/RESOLUTION.md), an error of 0.001 per reading gives a worst-case bound below 0.024 on each visible transfer.

## Which alternatives can the listeners distinguish?

The [Collider replay](forward.mjs) uses the compiled strict branches in both orientations. It advances the two registers directly and checks every opposite copy. On the complete Level 1 sphere the vacancies 3, 11 and 66 facing doubles 1, 10 and 25 have the same two possible transfers. This is a check of the strict columns on that wiring. The Level 202 calculation uses the archived face schedule. The following controls change only the launch.

| Launch at the six contacts | Four inferred transfers | What the test decides |
| --- | --- | --- |
| Registered | −3, −3, −3, 0 | A nonzero parent and a neutral product |
| Each product carries half of −3 | −3/2, −3/2, −3/2, −3/2 | The listeners detect the changed law. One distinct value alone cannot prove the products identical. |
| Add 3/2 per unit of load | −3/2, −3/2, −3/2, +3/2 | The parent has zero charge. The products have opposite signs. |
| Inject −1/7 at the third visible contact | −3, −3, −1/7, 0 | A third possible value would contradict the two-response hypothesis. |

The other two conversions border no active faces. The local records at vacancies 1597173665 and 1597173426 give 0 and −3. Neither can affect either listener at any update. Injecting −3/2 on the first produces an identical trace. An unrestricted initial electric preparation is also ambiguous. Add a unit outward gradient at vacancy 1597173417 across its incident seams. The launched reading at that contact changes by one. Every face circulation is unchanged because the differences telescope around a closed face. This perturbation vanishes at the two listeners and stays invisible forever. The preparation and the quiet-service premise matter even with perfect resolution.

## A separate check using the original partner

On the [idle corrected terminal cohort](../../../runs/level202-r3000/signed-detector-summary.json) the partners' signs matched on 42 of 98 X comparisons, 65 of 124 Y comparisons and none of 119 Z comparisons. These are seeded simulation draws. The [native implementation](../../../coupled/coupled_run.cpp#L255-L267) inserts the loss of transverse correlation in this reader. These counts have no independent weight as a charge measurement.

The reason can be checked from the two signed material amplitudes per collar. A transverse alignment exchanges the two product words. With an unread link, only amplitudes having identical final link and collar records interfere. Different electric translations give equal signs with probability ½. Equal translations preserve the singlet and give probability zero. A separate retained marker of which product arrived restores probability ½ even for equal translations. The test isolates a distinction in the record, with no information about the size or common offset of a nonzero charge difference.

**OW-01 is locally Partial.** The strict products have a whole charge and zero on this instrument. The [producer](../../../coupled/electric_run.cpp#L101-L105) requires a neutral upper response and equal lower and double responses. The remote comparison resolves the absolute offset of that instrument relative to a vacancy. Independent selection of its coupling is open. The [maintainer's ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) requires the reading to follow from the process. The expected mark is 🚧 and filing is on hold.

## Reproduction

Use Python with SymPy and pytest from the RER root. The first command uses saved Collider launches. The second regenerates them from the named checkout. Only an explicit `--write` with `--collider` replaces the receipt. The final command rechecks the bounded source windows and the hash of the archived field trace against the mounted release using the archive reader.

```sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/remote_charge
python3 -B "$p/recover.py"
python3 -B "$p/recover.py" --collider ../large-defect-collider
python3 -B -m pytest -q "$p"
(cd Lean && lake env lean -DwarningAsError=true "../$p/TwoListeners.lean")
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.experiments.native_record_provenance.measure --archive "$ARCHIVE"
```

Set `ARCHIVE` to the observations directory in the [run guide](../../../RUNS.md#local-data-and-collider). The [receipt](readings.json) carries the release, aperture, field and input hashes. The [design](DESIGN.md) identifies the code revisions. The Lean proofs verify the implications given the observed values, the response rows and the named premises. Python checks those rows from the chart. The Collider supplies the material terms and a separate forward implementation.
