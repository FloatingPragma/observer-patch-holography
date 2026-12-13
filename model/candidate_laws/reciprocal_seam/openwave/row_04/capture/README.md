# Can two receivers catch the signal from one opening?

**Yes, if their openings are staggered.** The pair at 10–11 opens for one record, then closes. After 43 free records the pair at 26–60 opens. Two records later the pair at 65–67 opens. Both compare two records after that. The receivers can discard the radiation and still recover quantum correlations with the source. Nobody sends them the source result. They compare trial records afterwards.

This is a simulated follow-up on the complete Level 1 sphere, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the chart and sender contact. The additional blanks, clocks, coherent apparatus and starting field are commissioned. These results leave the [prepared radiative packet](../quantum_flight/README.md) and its grade unchanged.

[Design and pilot](DESIGN.md) · [Proof and error budget](PROOF.md) · [Six inputs](reports.json) · [Comparison](comparison.json) · [All flags](ports.json) · [Lean](Capture.lean)

## What the stations can distinguish

* **Simultaneous openings fail structurally.** With one write per contact, no further intervention and a common stop, even many disjoint pairs see compatible aspects of the wave. A single measurement followed by preparation reproduces all their final address results. One pair alone has the same limitation. Staggering two pairs by just one record is enough on the selected apparatus.
* **Sending six known inputs.** Count each receiver sign jointly with the source's successful blank. Keep both failure ports in the denominator. The success fraction varies from 0.005034 to 0.994966. An integer combination of the joint reports must be at most zero if a measurement followed by preparation suffices. With the chosen detector it is positive at delays 14, 42, 43 and 44 of 0 through 50. Rechoosing the detector separately at every setting gives 28 positives in 139 settings, including durations two and one at delay 43. All 44 simultaneous controls lack a positive lower bound.
* **Keeping every opening.** At each station copy the address coherently to a private pointer and correct one sign locally on a coarse flag. Include all eight flag combinations. The source goes back to blank before flight. On comparing all three pointers, the same detector excludes a mixture of separate preparations across the source and the two receivers together. This is production of shared entanglement. Deterministic delivery of an unknown input remains open.

| Trial at delay 43 | Lower score | Upper score |
| --- | ---: | ---: |
| Six inputs, holds 4 and 2 | 0.000160641 | 0.000164742 |
| Same, private irreversible source location mark | −0.031686213 | −0.031682112 |
| Same, shuffled trials | −0.000400239 | −0.000396138 |
| All flags, holds 4 and 2 | 0.000323332 | 0.000327434 |
| All flags, no local correction | −0.125002051 | −0.124997949 |

Shuffling preserves each source flag rate and the receiver reports averaged over balanced inputs. A radiating source and two stationary receiving pairs explain all the readings. The result detects information in a shared comparison. It establishes neither travel of net charge nor autonomous motion of a persistent body. No coherent alternative matching all the joint reports could be distinguished here.

Each interval allows 10⁻⁶ absolute error per specified expectation. These are calculated records, with the contact and detector selected by exploration. A negative score is inconclusive. [Direct electric and flux propagation](verify.py) agrees with [mode propagation](acquire.py) on every setting. The proof explains why extending the same ideal clocks would give arbitrarily late positive appointments without guaranteeing any particular late result.

## Replay from RER

The 44 simultaneous controls each have two eigenvalues within 10⁻¹² of zero. Different solvers can select different directions in this pair. The [integer directions](simultaneous.json) come from replaying the [six inputs](reports.json) with [the selection rule](PROOF.md) on macOS. They reproduce every published interval. For each control the reader checks the two eigenvalues and the gap to the third. It checks both the norm error and the projection outside the pair against the rounding allowance √16 × 0.5 × 10⁻⁵. It then computes all weights and bounds from the reports and the chosen direction. The other 95 settings, including the fixed detector, use a fresh fit.

Omit `--archive` to check the deposited geometry alone.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.capture
p=model/candidate_laws/reciprocal_seam/openwave/row_04/capture
.venv/bin/python -B -m "$m.acquire" --archive
.venv/bin/python -B -m "$m.read"
.venv/bin/python -B -m "$m.verify"
.venv/bin/python -B -m pytest -p no:cacheprovider --import-mode=importlib -o consider_namespace_packages=true -q "$p"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$p/Capture.lean")
~~~
