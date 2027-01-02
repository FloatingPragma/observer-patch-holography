# Change only the ordering of contacts

**2a and 2b · level-indexed repair v0.1 · complete Levels 0 and 1.** The [first test](README.md) chooses a local ordering that forces ties under reciprocal travel. A second ordering tests whether this conclusion requires the choice. The final law remains open.

Keep the charts, initial funds, sources and full release. Change only first doors and priorities. Grow a tree from the least numbered station with two working contacts. Visit the stations in reverse breadth first order. Insert their working contacts into one list, using the first rotation consistent with earlier insertions. Each station still has its tree contact to place, or has only two working contacts. Thus at most two contacts already have a fixed order. A rotation can always match them. Use the resulting local orders for both issues and receipts.

**Forecast before this control.** The same marks should arrive in the same numbered groups through exactly the same neighbours. A single positive reciprocal duration should now fit with strict local dates throughout the selected groups, even with no change of flight time from contact to contact. This tests the dependence on ordering. The comparison between mountings cannot time any event directly.

## What changed

Both [control releases](order.json.gz) settled. The native kernel agreed in both traversal orders and with the scalar service. The [reader](verify.py) matched another 1,883 working transfers on Level 0 and 40,955 on Level 1. All 185 and 785 forecasts respectively retained their original group and delivering neighbours. Relative to mounting A, 96 and 421 first receipt numbers changed. The single omissions were tested in the original experiment. This control uses all five marks.

Here is a strict assignment of dates for the control. Give the working contacts ranks 0 through $E-1$ on the one list. For a contact of rank $j$ set its centre to $2j$, adding $10C$ for each subsequent group, with $C=4(E+1)$. At even stations put the issue $2C$ before the centre and the receipt $2C$ after. At odd stations put the receipt $C$ before and the issue $C$ after. All transfers last $C$ in both directions. The ranks increase strictly in both lists. A sink issue fits one unit after the preceding rank or at offset −1 if first. All local lists fit into disjoint windows. This constructs dates for the selected groups only.

So the propagation result survives a mounting that removes the forced ties. The original timing conclusion uses the particular closed walks in the [two orderings](TIME.md). Its generalization to arbitrary door settings would be false.

Run `python -IB order.py` with the native dependencies. The [control script](order.py) checks the uncompressed JSON against the archive. Its SHA-256 is `ae1985c23f4eae1fbdd96ebf108557bdbaaf36ca91787187f325b5a7db46a4df`.
