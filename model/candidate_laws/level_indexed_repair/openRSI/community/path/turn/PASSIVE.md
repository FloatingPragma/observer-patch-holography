# The last full comparison can arrive without a request

**2a and 2b · [Twelve releases](passive.json.gz) · [Independent replay and native acquisition](passive.py)**

On both placements P records exactly the same **3,964 ordinary entries** under two preparations. P can still tell which branch received the extra supply. The date on the **835th payment from H** is **1479 for C and 1480 for D**. There is no later grant, query or enrollment signal. One more or one fewer unit at H at opening removes the distinction from P's entire record.

The [controlled turn](README.md) used a payment to distinguish two orders. This comparison uses an asymmetry that arises when H can afford only two of its next three payments. It gives a passive detector on a specific preparation. It does not execute the controlled turn.

## Preparation and reading

Use [the same ten registers](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/README.md) on Level 2 and the bounded Level 202 patch. P is 0. H is 33 or 3. Use the default priorities and the second orientation. The door after the outer station at each near station leads to its buyer. P and H point at each other. Both arms of H point towards H and their outer stations point inwards. H pays in cyclic order P,C,D. Use blank masks.

Start with one unit per register and 1,024 extra each at P and H. Add 84 at each of the outer stations of A,C,D. Choose C or D and add three at its near station and one at its outer station. The two preparations have equal cost. For the controls change only H's opening by $-1$ or $+1$. Run the ordinary service to settlement. The branches and their collectors are supplied. The two buyers count their own receipts. An issue to the other buyer carries the issuer's current receipt number.

## The prediction from the earlier books

Index both kinds of entries from one after opening. At H the 834th issue to P is entry 3977. By then H has received 1,477 payments and issued 2,499 before that issue. H has $1024+1477-2499=2$ available in the nominal run. The controls leave one or three. The same hand starts at P. The earlier full turns give C and D identical purchases. Exchanging their initial supplies exchanges their replies. Their sum and the dates carried to P agree.

Just before this comparison C and D each paid its outer station from its 833rd H payment. Each has spent its available credit and will next pay H. The [replay](passive.py) checks the respective receipt and issue counts, the next doors and the matched responses from the outer books. Just the chosen outer station repays the near one. P will also pay H once.

* **Two available.** H pays P and C. If the outer reply also goes to C, both credits there give just **one** reply to H. The second door goes elsewhere. If the outer reply goes to D, the two funded branches each reply once. H then pays D and P, so P gets $1477+1+1$ or $1477+1+2$.
* **Three available.** H pays P, C and D. Either way both branches reply, then H pays P at 1480.
* **One available.** H pays only P. P and the chosen branch each reply. The initial forecast of 1479 for the next payment to P failed. H has two available and must now pay **C and D**. The other branch replies before P can be paid. The correct date is 1480 on both.

| H opening surplus | C selected | D selected | P's full records |
|---|---:|---:|---|
| 1,023 | 1480 | 1480 | Identical |
| 1,024 | 1479 | 1480 | First difference at receipt 1469 |
| 1,025 | 1480 | 1480 | Identical |

In the nominal pair the first difference is P entry 3961, even though the issue and receipt symbols continue to agree through settlement. In the lower control at Level 2 an A receipt precedes the return from H, carrying the old mark 1477. On bounded 202 it follows H. Match the 835th payment from H to compare the same reading.

## Replay and scope

Run `python3 -IBS passive.py` to reconstruct all ten books and both streams of delivered dates through settlement. With NumPy and the reference compiler, `python3 -IB passive.py --native` also regenerates the archive in both traversal orders. The [one-unit experiments](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/SINGLE.md) and this test use different openings.

The first discriminating reading at P follows from the earlier paid doors and the one-reply limit for each door. The amount and location of the opening stock are prepared inputs. The result supplies neither a freely moving excitation nor a conversion from receipt counts to physical duration. The controls exclude reading the branch order from the mere presence of the extra opening stock at one branch.
