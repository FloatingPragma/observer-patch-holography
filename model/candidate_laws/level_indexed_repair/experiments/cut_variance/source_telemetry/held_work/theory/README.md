# What does a receiver remember between two source placements?

On bounded Level 202 opening 1500, home 10 receives **17 then 16** units when the laboratory uses source placements 0 then 12. It receives **16 then 17** for placements 4 then 8. Both books end 33 receipts past the same opening, home 11 has 13 new receipts, and the two homes pay for 11 tasks at 23 and 4 at 22. Repeating placement 0 uses the same total budget but leaves home 11 one receipt short of the balanced pair. Its four tasks still get paid.

**2a · Work and 2b · Agreement.** In each stage, admit the four units in its placement. Keep 10 and 11 mounted, holding every receipt from both stages. In the probe arm, send another 32 unmarked units from home 0 after each placement. Every other home forwards along its usual cycling doors until each unit reaches a gate or collector. Only then let the gates pay their tasks, with the task recipients holding their own payments. Each receiver reads its local credits, and the matching issued and received door ordinals identify every task. The two stage cuts specify the laboratory protocol.

| Opening | Extra units at 0 per stage | New receipts at 10, 11 | Tasks at 23, 22 | Receipts for repeated placement 0 |
| --- | ---: | --- | --- | --- |
| 1499 | 0 | 0, 4 | 0, 2 | 0, 4 |
| 1499 | 32 | 31, 13 | 10, 5 | 31, 13 |
| 1500 | 0 | 1, 4 | 1, 1 | 1, 4 |
| 1500 | 32 | 33, 13 | 11, 4 | 33, 12 |
| 1501 | 0 | 2, 2 | 1, 1 | 2, 2 |
| 1501 | 32 | 33, 11 | 11, 4 | 33, 11 |

**Why the balanced pairs agree.** In either 0+12 or 4+8, the two source stages combined grant homes 0 and 2 two units each, and homes 4, 13, 6 and 1 one each. The probe grants at 0 are also identical. Remove the held gates from the forwarding graph and identify all incoming doors to each gate by their destination. Every other forwarder clears. The finite settlement theorem forces equal payment counts at *every individual forwarding door* for equal site-by-site grants from one opening. Summing incoming doors gives a separate prediction for each gate. The new task payments depend on those receipts and the gate's own opening door. The proof also covers each pair in reverse order. Intermediate journal entries can differ. [Settlement theorem](../../../../../../../../Lean/ObserverPatchHolography/PayRule/Settlement.lean) · [Application to two switches](Carryover.lean)

The earlier four **fresh** measurements at gate 10 on opening 1500 with the probe were 17, 16, 16 and 16 on placements 0, 4, 8 and 12. Thus the diagonal sum exceeds the other sum by one. We included the probe arm to investigate this known interaction. When the second stage retains the forwarding hands from the first clearance, that contrast is exactly the difference between two measurable changes in second-stage receipts. Writing `R(j|i)` for a second-stage count and `R(j)` for a fresh count, the fresh contrast equals

    [R(12) − R(12|0)] − [R(8) − R(8|4)].

This identity identifies a transport contribution to the observer's work record. The source placements, holding of gates and probe funding are supplied. A gravitational source would still have to predict an independently measured distance, bearing or motion on the same preparation. The repeated-placement control changes the forwarding-door counts on every opening and dose, although five of its six final gate-count pairs coincide.

**Scaling test.** Independently calibrate a harmonic response with value one at the chosen gate and zero at the other outlets. At a forwarding home let (a,b,c) be the response increments at its three doors in opening order. Their sum is zero. The [distributed counting theorem](../../../../local_service/screening/TwoGateCount.lean) writes the gate count as the sum of the responses at all grant sites plus one remainder per home. Its possible remainders are `0, a, −c`, whose maximum pairwise difference is `max(|a|, |b|, |c|)`. Let D sum these maxima over forwarders. Repeat each placement m times without resetting within its arm, starting each of the four arms at the same opening. The site-by-site grant terms cancel in the diagonal-minus-cross comparison. Pairing its four remainders into two differences therefore bounds the difference of mean gate receipts **per placement** by D/m. This is a prediction about cumulative gate receipts under a fixed mount. The table above needs no harmonic calibration.

Run `python3 -I -S -B replay.py` to match the archived [stage books](carryover-books.json.gz) to both ends of every internal ticket. The reader checks every first stage against the original single-placement arm after stripping telemetry, and compares all four balanced final sets of door counts and task books. Use `python3 -I -B replay.py --native` with NumPy and the native compiler to regenerate the books. Compile the proof from the RER `Lean` directory with `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/source_telemetry/held_work/theory/Carryover.lean`.
