# Do the opposite charge's movements help predict the release sign?

**1 · 2a · 2b.** Both panels favor retaining those transfers. This
comparison is exploratory because we had already inspected the signs
when we wrote the [follow-up plan](CURRENT_PLAN.md). It tests one
conditional explanation of those signs.

Home 0 uses the [same sealed deliveries](PLAN.md) as the first comparison.
The other endpoint verifies the delivery. Count each release once.
Use the first 22 active labels at each origin, with reference interval
$\pi/(6\log 3)$ per write. Selection uses that whole window and includes
like-charge encounters with the specified hand permutation. This is a
retrospective comparison with shared settings.

For each vacancy hand, omit the electric kicks due to the selected
doubles' moves in the link calculation. Reverse the roles for a double
hand. Include every swap of a living source with a single, including
any before cancellation on its last write. Exclude cancellation and
subsequent neutral movement as sources. Across the L3 window the selected
vacancies and doubles make 623 and 633 moves. Across L2 they make 1,042
and 1,001. A kick at a close only affects later writes. Both calculations
retain the actual appointments, swaps, opening contrasts, hand rotations
and detector settings. Recompute the loop response after each changed
update. The omitted calculation is a decoder control on the same records.

For the sign actually recorded, let $p$ and $q$ be the full and omitted
probabilities. Sum $\log[(p-10^{-7})/(q+10^{-7})]$. Compare **only the
joint score** in each panel to $\log(200)=5.2983$. Arrows run from the
omitted source to the hand measured. Each entry gives score and sign count.

| Panel | Double → vacancy | Vacancy → double | Joint | Largest reader disagreement |
|---|---:|---:|---:|---:|
| L3-1553001 | 1.821 (56) | 8.283 (59) | **10.103 (115)** | 5.31 × 10⁻¹⁴ or less |
| L2-1552001 through 1552006 | 8.134 (74) | 10.906 (79) | **19.039 (153)** | 3.90 × 10⁻¹⁴ or less |

The six L2 scores range from 0.275 to 5.428. Keeping the same source
masks but summing only targets without like-charge meetings gives 1.708
on L3 and 5.606 on L2. These descriptive subsets show how much the
comparison depends on the track convention and sample size.

The [two readers](cross.py) agree on both full and omitted probabilities
within the padding. [Checks](test_cross.py) recover the original signs
and probabilities, match the [meter's sources](meter.py) on every close
with a subsequent opening, preserve the pulses, and detect a later change in a
crossing matrix even on a seam with no earlier omitted kick. Disagreement
between readers gives a numerical check. A rigorous bound is open. The
result leaves other electrical explanations open and supplies no speed,
range, stress or gravitational shift. A new independent panel would be
needed for confirmation.

Reproduce [the scores and individual signs](cross.json) from the repository
root with `python -m model.candidate_laws.unison_thread.passage.cross`.
