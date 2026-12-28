# Can a choice after a return locate the next one?

**Janus Scatter · echo experiment with a controller · 1, 2a and 2b.** A question chosen after the first answer identified every reciprocal contact on both spheres. After settlement, the signs of all 8,843 sharp returns on the selected paths matched the rule for a choice two contacts away. Checking that relation took reports from the other homes. The final law remains open.

[Plan](RETURN_PLAN.md) · [Local operation](law.py) · [Readings and digests](survey.jsonl) · [Two phases on the same panel](PHASE.md)

## 1 · What changed at the homes?

Number each home's entries from its opening at zero. At entry 2 it receives the complete words answering that opening. The second sign of the fresh B answer on contact zero selects a launch now ($R=2$ for plus) or one entry later ($R=3$ for minus).

The [comparison service](../../janus/law.py) exchanges signed pulses while writing a page. A received word enters the next journal entry. The detector dates the **complete recorded word**. It makes no claim about the earliest access to a pulse inside the service.

Use the [corrected echo](COMPARISON.md). At launch multiply the three planned departures by the three fresh second signs specified in the plan. Call the proposed signs $X$. At entries 4 and 5 a reflecting home takes a switch $T$ from the outward second sign one slot past the steering slot. These unused reports are fair signs independent of the steering decision by [pole reversal](README.md).

* **Live** sends $X$ on axis A and multiplies reflections at 4 and 5 by $T$.
* **Fixed** sends $X$ and keeps the ordinary multiplier $-1$.
* **Sham** records both proposals and applies neither.

The [audit](survey_sensor.py) checked departures, matching prefixes before each intervention, identical second signs and identical routes across all three settlements for each opening.

## 2a · Which answer can the sender predict?

The audit uses delivery addresses to match copies. The [blind reader](blind.py) gets only each author's $R$, $X$ and fresh B verdicts at entries 3 and 4 in local slot order. For each launch slot accept each candidate slot whose mean product $X B_{R+1}$ exceeds $d/2$, with $d=1/\sqrt5$ the A to B overlap. Here the index denotes the author's entry.

On 1,024 calibration openings per size the live answers gave a unique reciprocal chart matching deliveries on all 60 and 240 directed slots. The smallest accepted sums were 370 and 368 against a cutoff of 228.97. The largest other sums were 116 and 152. Sham maxima were 116 and 140, with no accepted links.

For a wrong slot the product has mean zero. The proposed sign contains a fresh fair multiplier that enters no other departure at launch and cannot change the steering slot. A different B detector one exchange later has no input from this multiplier. In the sham the same holds at every slot. On the true link the live mean is $d$. A one-sided Hoeffding bound at distance $d/2$ gives at most $2(60^2+240^2)e^{-1024/40}<10^{-6}$ for any error in the two live or two sham charts combined under independent releases.

Freeze that chart. Home 0 slot 0 reaches slot 2 of home 1 on 20 homes and slot 2 of home 4 on 80. At launch the sender knows its own $R,X$. The detector extracts B by a fixed slice independent of both settings. The scorer pairs these readings with the launch log.

A sharp launch of $X$ gives mean B answer $dX$ at the partner's next entry. The sender receives the complete word at $R+2$. The earlier answer precedes the launch's effect. For the later answer, the sender's next departure still draws on words sent before the neighbours received $X$. The unused launch signs cannot steer it. Hence predict mean product $d$ at the selected receipt and zero elsewhere, including both sham receipts.

Each row uses the reserved openings with the indicated $R$. The last two columns pool slots descriptively.

| Homes | Arm | R | Home 0 count | Receipt 4 | Receipt 5 | All slots | Pooled means at 4, 5 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | Live | 2 | 494 | 0.506 [0.325, 0.687] | -0.004 [-0.185, 0.177] | 30807 | 0.447, -0.004 |
| 20 | Live | 3 | 530 | -0.008 [-0.183, 0.167] | 0.430 [0.255, 0.605] | 30633 | -0.014, 0.452 |
| 20 | Sham | 2 | 494 | -0.020 [-0.202, 0.161] | -0.016 [-0.197, 0.165] | 30807 | -0.001, -0.004 |
| 20 | Sham | 3 | 530 | -0.091 [-0.266, 0.084] | 0.004 [-0.171, 0.179] | 30633 | -0.011, 0.006 |
| 80 | Live | 2 | 486 | 0.527 [0.344, 0.709] | 0.016 [-0.166, 0.199] | 121821 | 0.447, 0.004 |
| 80 | Live | 3 | 538 | -0.045 [-0.218, 0.129] | 0.398 [0.224, 0.571] | 123939 | 0.004, 0.449 |
| 80 | Sham | 2 | 486 | 0.053 [-0.129, 0.236] | 0.037 [-0.146, 0.220] | 121821 | 0.003, 0.003 |
| 80 | Sham | 3 | 538 | 0.007 [-0.166, 0.181] | 0.015 [-0.159, 0.189] | 123939 | 0.007, -0.004 |

Conditional on the launch entries, the 16 home 0 means have simultaneous 99 percent Hoeffding intervals with half-width $\sqrt{2\log(3200)/N}$ for $N$ openings. Each interval includes its prediction and excludes the other value.

## 2b · Can another home change the return?

Take every path $h\to j\to k$ through three different homes, for example $0\to1\to3$ on 20 homes and $0\to4\to12$ on 80. Require $h$ and $j$ to launch at the same $R$ so a later launch at $j$ cannot overwrite the signal. On 20 homes receipt 7 is unavailable, so only $R=2$ enters.

At $R+1$ require $j$ to turn the launch toward $k$. At $R+2$ require $k$ to reflect. These gates have probability $(2/5)(1/5)=2/25$ given eligibility. In the complete words from $j$, sender $h$ reads the B verdict on the slot toward $k$ at receipts $R+3$ and $R+4$. Score both on **every reflection**, before any selection on the last turn at $j$.

The [path reader](return_path.py) checks gates and compares $k$'s disclosed switch $T_k$ after settlement. At launch $h$ can forecast the conditional relation, but cannot know $T_k$. Predict zero for the early mean of $XT_k B$ in both arms. At $R+4$ the input to the live B comparison was $XT_k$, giving mean product $d$. The fixed input was $-X$, giving zero.

| Homes | R | Paths | h at R | Eligible | First turn | Reflections | Distinct switches | Sum of squared multiplicities | Last turn |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 2 | 122880 | 61614 | 30736 | 12242 | 2354 | 1946 | 3232 | 978 |
| 80 | 2 | 491520 | 243642 | 120288 | 48157 | 9675 | 7970 | 13281 | 3777 |
| 80 | 3 | 491520 | 247878 | 124524 | 49691 | 10106 | 8207 | 14174 | 4088 |

| Homes | Arm | R | Reflections | Early | At the return |
| --- | --- | ---: | ---: | ---: | ---: |
| 20 | Live | 2 | 2354 | -0.014 [-0.109, 0.082] | 0.432 [0.351, 0.514] |
| 20 | Fixed | 2 | 2354 | -0.014 [-0.109, 0.082] | 0.023 [-0.073, 0.119] |
| 80 | Live | 2 | 9675 | 0.004 [-0.043, 0.052] | 0.441 [0.401, 0.482] |
| 80 | Live | 3 | 10106 | 0.000 [-0.047, 0.047] | 0.437 [0.397, 0.477] |
| 80 | Fixed | 2 | 9675 | 0.004 [-0.043, 0.052] | 0.022 [-0.025, 0.070] |
| 80 | Fixed | 3 | 10106 | 0.004 [-0.043, 0.051] | 0.004 [-0.043, 0.051] |

For the live return, condition on the preceding words. Each selected comparison uses a distinct fresh probe since the turn at $j$ fixes the input slot for each output. Set $W=N$ for $N$ reflections. For both early readings and the fixed return, condition on the gates, launches and that score's B verdicts alone. Never condition on the paired arm since the live and fixed answers together can reveal the switch. The unused second signs at $k$ remain independent fair signs. A switch shared by $m$ paths in one opening has coefficient of magnitude at most $m$. Use $W=\sum m^2$ from the first table, grouping by opening and switch home.

The 12 conditional means form a separate simultaneous 99 percent family with Hoeffding half-width $\sqrt{2W\log(2400)}/N$. Each interval separates zero from $d$ in the predicted direction. Both families assume independent ideal openings and fresh probes. Endpoints round outward. Seeded replay checks implementation. Treat the two launch times separately. Selecting paths by the last turn at $R+3$ could bias the appointed B verdict at that entry.

**Sharp return.** Now also require $j$ to turn back toward $h$ at $R+3$, giving probability $4/125$ from eligibility. The sharp sign on the slot toward $h$ at receipt $R+4$ equalled $XT_k$ on every live path and $-X$ on every fixed path. Guessing $-X$ on live paths matched 493 of 978, 1,973 of 3,777 and 2,041 of 4,088 in table order.

A predictor given launches, paths and all gates, with no report revealing the switches, must commit before seeing the replies. Matching every live sign requires guessing one fair sign per distinct switch on the selected paths. Its chance is at most $2^{-D}$ in each row, with $D=905,3510,3774$ respectively. That bound excludes access to the random tapes, other paths revealing the same switch and the matched control. At launch the sender does not know the later gates or the switch. It can predict the conditional relation and check it when the other homes disclose their reports.

A classical relay suffices. For example, assign entry $r$ the label $2r$ and each inter-entry relay cost one. Delay only home 0's third entry by less than one unit. Every required word still arrives in time. All scores agree while the adjacent durations differ. The records identify a sequence of exchanges. The [stronger timing test](BARRIER.md) drops discretionary waiting altogether. Even disclosing every commitment except one leaves a sharp interval. Proper time, metric range and gravity remain open.

## Replay

The [panel](panel.py) uses 54100000 through 54102047 on 20 homes and 54200000 through 54202047 on 80. At each size the first 1,024 calibrate and the next 1,024 test the returns. The [two implementations](release.py) compare complete journals through the terminal receipt, including forwarded openings. The [survey](survey.py) records SHA-256 digests for each half, both for the journal digests and for the exported packets with their seeds and journal digests. The phase reader checks the exported packets against both halves of the survey before scoring.

From the repository root set OPH_REPLAY_KERNEL to the [pinned Collider](../../janus/pinned.mjs) kernel directory.

~~~sh
set -o pipefail
d=model/candidate_laws/janus_scatter/echo_wave
p=model.candidate_laws.janus_scatter.echo_wave
out=$(mktemp -d)/settlements
python -B -m "$p.panel" "$OPH_REPLAY_KERNEL" "$out" --survey
python -B -m "$p.survey" "$out" | diff "$d/survey.jsonl" -
python -B -m "$p.phase_panel" "$out" "$d/survey.jsonl" | diff "$d/phase.jsonl" -
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_survey.py" "$d/test_return_path.py" "$d/test_phase.py" "$d/test_readings.py"
~~~
