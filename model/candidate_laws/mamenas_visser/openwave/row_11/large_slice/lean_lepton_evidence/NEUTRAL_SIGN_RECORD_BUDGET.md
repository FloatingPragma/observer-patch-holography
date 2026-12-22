# Which exchange sign can observers keep during a neutral transfer?

On seven held 10M bookings, observers can keep either one of the two contact signs on the prepared coherent instrument. For each retained value the same accepted current has neutral Bell fidelity above 0.9917. The paired charge-rate contrast stays above 0.034 with the sign outcomes joined. These are simultaneous 99% bounds. One retained sign halves the accepted rate. Keeping the sign product alone instead gives the same pooled conditional law as copying both signs, with calibrated fidelity below 0.930. [Replay](neutral_sign_record_budget.py) · [Counts and exact probabilities](neutral-sign-record-budget.json)

## Fix the route and allow different public reads

Use the contacts at owners 7,961,449 and 7,961,444 and the reciprocal gateway from the previous neutral transfer. Replay the first and seven held internal and gateway bytes against the pinned source. Keep the same independently commissioned marked partners, neutral line reference, signed charge-change detector and outgoing marked tag. Separate probes calibrate the first booking setting and the receiver phase. The fixed analyzer uses $r=55/256$ on the first and all held bookings. [Archive and preparation](NEUTRAL_PARTNER_FIDELITY.md) · [Coherent sign projection](NEUTRAL_SIGN_ERASER.md)

Let $s,t$ label the two mixed-contact signs. In a given receiver amplitude, let $A$ and $B$ be the two route amplitudes with their independently read phases. Multiplying the amplitude $tA+sB$ by the analyzer coefficient proportional to $t-rs$ gives $u+st,v$, where $u=A-rB$ and $v=B-rA$. Common normalization factors are suppressed here and kept in the replay. For a fixed value of either one sign, coherent addition over the other sign gives $2u$. Each recorded value therefore has the same normalized law as the no-record arm and one quarter of its rate. For the copied sign product the same-parity terms add before probabilities are counted. Its two retained amplitudes are $2(u+v)$ and $2(u-v)$. The resulting pooled rate is twice the rate with both signs copied individually. Their normalized pooled laws coincide. These finite implications apply separately to every terminal receiver amplitude. [Checked identities](NeutralSignRecordBudget.lean)

## Compare imperfect monitoring on independent frames

For each simulated sign monitor let $g_s$ or $g_t$ be the real overlap of its two normalized record alternatives. Zero denotes an orthogonal copy and one denotes the same monitor output in both alternatives. Independent monitors have a product Gram matrix, which the replay applies directly on the four sign routes. In the two-arm mixture the parity component has normalized weight $(1-g_s)(1-g_t)/(2(1+g_sg_t))$. The two payloads agree on each sharp label rate, so the same signed contrast persists through the monitoring control. The $15/16$ overlap on both monitors gives calibrated conditional fidelity above 0.9917 at all held dates. With $3/4$ on both monitors, a held fidelity upper bound falls below 0.981. These overlaps are supplied settings. [Independent monitor normalization](NeutralSignRecordBudget.lean)

Both labs conduct $2^{28}$ simulated starts per setting. They record each public-read group together with all four terminal coincidences and every refusal. The reported fidelity uses the accepted X, Y and Z comparisons with the separately commissioned phase correction. Counts on the two independently calibrated same-charge partners give all four rates in the matching contrast. The simultaneous interval covers both laboratories, all seven instrument settings and all bookings. A single optimized phase on the pooled copied records still gives exact fidelity below 0.963 at every held date. Corrections or selection rules acting separately on new retained outcomes define a different observer comparison.

This closes the one-public-sign premise for phase-preserving current on the supplied instrument. The original tape supplies the appointments and posted bytes. Native delivery still requires a source-linked charge-changing operation and independently identified charged partners. [Finite charged-current dictionary](../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean)

From the research root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.neutral_sign_record_budget
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lean_lepton_evidence/NeutralSignRecordBudget.lean)
```
