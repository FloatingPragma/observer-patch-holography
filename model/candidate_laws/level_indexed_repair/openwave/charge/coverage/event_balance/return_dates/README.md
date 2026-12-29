# Can outlet 35 identify a source from the date on a returning probe?

**Yes, on the enrolled two-source preparation.** Both grants have already exited through 35 when it starts paying for probes. Its fourth probe brings back two different readings of observer 0's clock, depending on the earlier source. A second grant between the release and the probe can conceal the source order from 35 for every subsequent ordinary interrogation. Observer 12 still has a paid way to distinguish those orders and report the answer to 35. [Observer receipts](receipts.json.gz) · [Independent reader](read.py)

### How 35 reads the return · measurements and agreement (2a, 2b)

Fund observer 1 fourteen times on the complete Level 0 opening 5007, clearing each grant. Fork that bank, admit one grant at 0 or 1 and let it clear. Observer 35 receives twice and makes the same two payments on each arm. Both received packets carry the date 115 from observer 0. Now 35 admits a grant of its own, waits for clearance and repeats. Each admission marks an interval in its own notebook. [Shared opening and measured door prices](../README.md)

| What 35 reads | Prior source 0 | Prior source 1 |
|---|---|---|
| First three probes | Three issues, no return | Same |
| Fourth probe, dates from observer 0 on 35's receipts 63 and 64 | 116, 117 | 115, 115 |
| Tenth probe, payments at 35 | Pays 28 | Pays 28, receives from 28 and pays 22 |

The fourth probe is the first difference when 35 reads the two date stamps and ten original-page slots carried on each payment. The tenth is the first using just its directions and admission marks. An independent mounting makes 35 the second clock reporter before settlement. Its public journal gives the same fourth-probe readings, with both arms reaching its local credit 64. The two dates are credits at 0. The experiment assigns no elapsed flight time to their difference.

**An unannounced extra grant.** Between the first release and the probing, admit either no additional grant or one at any of the 38 workers. Use only the directions between 35's own marked admissions *after* this intervention. The 78 assignments yield 61 distinct reports after 30 probes. Each report determines the original source except the one shared by “0, then 1” and “1, then 0”. At 29 probes seven assignments still belong to reports compatible with both initial sources. At 90 probes the same notebook also identifies which additional grant was made in every uniquely identifiable assignment. This is an exhaustive discrimination result for the 78 enrolled preparations. The count gives no probability law for how a late observer encounters them.

### Why the remaining two orders agree for arbitrarily long interrogations

In the two ambiguous arms, 35 has already received exactly the same four local entries, including the carried marks and pages. The intervening grant adds no entry at 35. A separate paid question at each of the 38 workers checks the next paying door and its emitted packet. All workers have one resident, and each worker's credit, debit, next door, five marks and ten retained pages match between arms. The two ordinary runs reach the same next service lane at clearance. Sixteen workers still have at least one different carried date. [Acquisition and controls](acquire.py)

The current credits at the two date issuers, 0 and 11, are $C=(115,112)$. Each old reading is at most its issuer's credit. At **22, 28 and 35**, each old reading already equals that credit on both arms. These are 35 and its only two working payers. For either clock component, replace every old value $x$ by $\max(C,x)$ for the purpose of the proof. Both arms then agree everywhere. Receiving a packet takes the maximum of the two marks, which commutes with this replacement. An issuer writing its next credit writes the same new value on both arms. Induction gives equality of the replaced readings at every future payment. At the three stations that started at the ceiling, the actual readings stay at or above it, so they themselves agree. Matching local holdings, doors and pages also propagate under each matched service. [Finite proof](Dates.lean) · [Native payment and clock update](../../../../../service.c)

Thus for every admissible finite continuation with matched funding and permissions, 35 receives exactly the same ordinary directions, payloads and dates. This includes choices based on 35's own reports. Other observers' old journals can still affect a decision about *which* operation to perform.

### A second observer can settle the order

On each compensated arm, one fresh grant at 3 pays 12. On that first receipt, 12 reads **(115,112)** for the order 0 then 1 and **(114,111)** for 1 then 0. The contact and its affordable work are identical. To report its reading, 12 spends two grants, advancing a third grant before the closing payment when the received date from 0 is 115. Otherwise it admits the third grant after the marker. In both trials 22 purchases one turn, including the marked payment to 35. Observer 35 decodes on its own entries.

| Record at 12 | Incoming payers at 35 through the first closing receipt from 22 |
|---|---|
| (115,112) | 28, then 22 |
| (114,111) | 22 |

The reporting rule and appointment for the closing marker are supplied apparatus. Forcing 12 to send early on both arms or late on both makes 35 give the same respective answer even though 12 still receives the two distinct dates. All six trials use the same funding at each station and end with the same contact counts. A cooperating observer has conveyed a fact about the release order that 35 alone cannot recover under matched operations.

For OW-01 and OW-12 these are source and apparatus controls. A late detector can infer a production history after the original work deposit has left. An electrical charge measurement still requires an independent response of the product or a calibrated bound on what changed in the apparatus. [Four-worker calibration and its limits](../local_calibration/README.md)

Run `python3 -IBS read.py` to join the receipts, `python -IB acquire.py` in the reference environment to reproduce the archive, and `lake env lean /absolute/path/to/Dates.lean` from RER's Lean directory to verify the clock implication.
