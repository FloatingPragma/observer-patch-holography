# When do two independently tagged decays actually occur? [OW-18]

A correct mass formula can hold in a run with no decays. To establish the observable reading, Ada must find at least one **jointly identified episode** in each of two recorded channels. A parent tagged on Monday and a matching pair of products seen on Tuesday cannot certify one decay. The bound below gives a positive event count from independently measured tags even with incomplete detection and overlapping backgrounds. The [payout control](vertex_tags.py) tests the matching step on ordinary Level 202 receipts.

## Which measurements would identify the two channels?

Freeze the incoming enrollment, downstream acceptance, cutoffs and event matching before testing the daughter assignments. Each episode starts with one incoming candidate. Enter the records of its daughters and matching event in the same row. Use one row per parent and disjoint track assignments. Veto unresolved alternatives, or count how many accepted rows they can spoil.

| Record | Independent measurement or comparison it requires |
|---|---|
| Incoming neutral parent | Measure production with the associated recoil and a strangeness-sensitive response. Use a separate baryon-sensitive response and a mass/flight window to distinguish the strange neutral meson and baryon bands. Bound competing parents in each band, regeneration, and upstream decays feeding the flight. For a neutral kaon report the mixing and decay-time acceptance. |
| Positive and negative outgoing tracks | Measure the two signed charges on the same vertex. Characterize each track’s response on calibrated preparations independent of that candidate pair. Use the common pion standard in both channels and distinguish the proton response. Establish unique assignments within the measured tags and mass bands, including any degenerate alternatives. The [positive-energy budget and gap test](README.md) can make this distinction without fitting the daughter masses from their own two-body closure. |
| Vertex and closure | Match the incoming track ending to the two outgoing tracks beginning within calibrated position, time and acceptance tolerances. Bound overlap of unrelated vertices, material scattering, conversion, track reuse and unseen outputs. Include nearby alternatives in assigning the parent. For an exclusive channel, require a proved zero residual or an independently justified threshold excluding every relevant additional product. Finite resolution gives an explicit bound on unobserved energy, including soft radiation. |

The two accepted patterns are a neutral strange meson parent with opposite-sign pion products, and a neutral strange baryon parent with a proton and a negative pion. The former supplies an operational kaon preparation distinguished from the pion daughters. The latter identifies the named hyperon decay. The actual measured response bands and their uniqueness on the law must support those names. If a different species gives all the same measurements within the claimed domain, its possible episodes consume a background allowance. No test here certifies a branching fraction or a pure neutral-kaon mass eigenstate from the production tag alone.

## A finite lower bound with no independence assumption

On one channel let $U$ be the enrolled episodes and $H$ the intersection of its observed parent, positive-track, negative-track, vertex and closure cuts. Count an episode once. For every possible reason $j$ that a row in $H$ can be falsely accepted, independently establish the eligible list $D_j$ and an upper bound $c_j$ on how many **distinct enrolled rows** that reason can spoil. Use all of $H$ if the affected rows are unknown. A background that can affect every row with no tighter bound has capacity $|H|$.

Make $c_j$ slots for cause $j$, and connect a row $h$ to those slots exactly when $h\in D_j$. Let $B$ be the largest number of rows matchable to distinct slots. Then

$$
  N_{\rm true}\ \ge\ |H|-B\ \ge\ \max(0,\ |H|-\textstyle\sum_j c_j).
$$

Every falsely accepted row has at least one actual error. Assign it to one such error. Since no cause can spoil more than its cap, these assignments fit distinct slots. This proves the inequality. It is sharp given only these caps and eligibility lists, since the rows of a maximum matching can all be spoiled in a compatible abstract assignment. For an upper bound on true episodes, apply the same construction to the rejected rows $U\setminus H$ with independently bounded causes of missed acceptance. If at most $M$ of them can be missed true episodes, $N_{\rm true}\le |H|+M$. False rejection reduces completeness. An unseen extra daughter can create a **false acceptance** and must be charged there.

Both lower bounds must be strictly positive, on the separately enrolled kaon and hyperon channels. This is a non-vacuity test of the full reading. The source and daughters can be calibrated on other preparations. The proof does not assume a particular accepted event is a true decay. A mistaken flight, a tag shared by several species or a repeated use of a single candidate may erase the entire surplus. Fractions on a calibration sample do not by themselves bound mistakes in these data. Either prove transfer of deterministic caps or give simultaneous confidence bounds for both channels on the target populations, including any selection and background extrapolation.

## What the reference-law notebooks already check

On the [three-outlet emitter](../charge_profile/terminal_work/README.md) the earlier paid cut gives the preparation sign of observer 32676884. A donor then deposits zero to three units. With the source open or shut we use both ends of each payment to ask whether it reached two different receivers in that episode. Each receiver’s increase in spendable work is also checked in a separate, positively marked work assay. Those assays use matched copies; the two direct receipts occur on the same original release. The old sign is a preparation tag measured **before** the subsequent deposits.

Of 192 enrolled release/shut windows, 24 have exactly two distinct payees. Eight with an earlier negative sign paid 32676887 and 32676891. Eight with an earlier positive sign paid 32676979 and 32676887. The remaining eight have the third sign. Comparing the eight negative-source tags with the eight receiver pairs from the positive-source class gives **zero joined episodes**. All 24 three-payee releases also pass either two named payees’ presence cuts. The source’s complete issues reveal the third payee.

As an arithmetic control on eight accepted rows, suppose two error causes can each affect either of the same two rows, and a third cause can spoil one row anywhere. At least five remain good. In a separate control erase one genuine receipt tag: seven observed episodes remain and the one admitted miss bounds the true total above by eight. These error caps illustrate the bound. Physical particle-background caps have yet to be measured. [Executable certificate and exhaustive small-set checks](vertex_tags.py)

Another experiment tests what could misidentify an earlier event even with a genuine dated original. A previously silent observer receives exactly the same report when two sources start together and when A clears completely before B starts. The distinct histories are distinguishable at the mixer. An accepted vertex that relies only on this late report would have to include the separated releases in its background bound. [Same late record, different source chronology](../annihilation/radiation_work/late_report/README.md)

The native records establish joint source and receiver incidence on these paid paths. They give no calibrated strange tag, meson or baryon mass band, decay vertex or missing-energy limit. **OW-18 has a conditional event-identification chain.** Its physical lower counts on this law have yet to exceed zero. Run `python3 -IBS vertex_tags.py` to reproduce the reference-law controls.
