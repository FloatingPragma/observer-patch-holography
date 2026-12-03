# Does fractional charge accompany a deformable winding on the same transferred endpoint?

The enrolled source sent a stock across one booked seam and the receiving station recorded the charge instrument’s output on its reciprocal incoming slot. We checked that copy against its source, and checked both copies of every signed sharp seam reading used on the spatial contour. For repair-formed stocks we also checked the untouched partner. All contours on the Level 202 slice had to stay entirely inside the certified reporting core. On the complete Level 1–4 spheres we also read the source’s sharp report from each eligible receiving observer’s sealed journal. Those journals propagate initial sharp facts. The incoming detector copy and the observers' signed seam comparisons are separate material records.

For each source and receiver we walked the boundary of the three faces incident on that station. Reciprocal interior edges cancel. We then enlarged that region by each adjacent exterior face. The change in circulation is exactly the signed sum on the added face. We call the local test a pass only when source and receiver have the same nonzero circulation and every enlargement at either site preserves it. The original and enlarged walks at the fixed test bookings are also checked to be single closed perimeters. This tests a bounded set of deformations. Transport follows the original material booking. These primary contours are written before that booking and stay readable after its return. A marked edge can be shared by the two enclosing rims.

## What the original receivers recorded

| Registered domain | Repair-formed weak-Z reads on distinct receivers with two certified rims | Same nonzero sum at launch and reception, surviving every enlargement | Receiver code −1 / 0 within that group |
|---|---:|---:|---:|
| Complete Levels 1–4 | 11 | 0 | 0 / 0 |
| Complete Level 10 | 38,368 | 14 | 10 / 4 |
| Level 202 core | 24,659 | 14 | 8 / 6 |

The Level 202 preparations with persistent signed sum −1 yielded five charged and four neutral outcomes. Those with signed sum +1 yielded three charged and two neutral. Both signs gave both charges on Level 10 as well. Local port pulses were allowed and are recorded with each witness. The code labels are assigned to the calibrated weak Z read. The strict birth and all specified block-preserving transports confine this original excitation to its two weak levels. Its booking cannot supply a fractional colour charge.

On the separately prepared five-level code, 159 original Level 10 signed detector readings and 113 Level 202 readings passed the same contour test. The original receivers covered only 76 and 65 of the 96 signed port and blade settings. These grouped readings do not resolve a +1/3 response on one selected stock. The public result includes all certified populations, original copied-read population sizes and conservative simultaneous uncertainty for the direct colour-to-weak contrast when the meter can resolve the weak unit. The denominator uses the upper-minus-lower weak comparison with the upper reference assigned zero. [Original and repeated measurements](results.json)

## Change the observed winding with the charge reader held fixed

On the complete 320-cell sphere, observer 0 booked a held stock to observer 3. We changed only two independently prepared loads on the neighbouring collar 1–66, keeping their total and the booking fixed. The two initial loads were (1,1), (2,0) and (0,2). On the respective preparations the enclosing sums at launch and reception were (0,0), (+1,+1) and (−1,−1). In each nonzero arm, one outward deformation at either station removed the lone mark. Observer 3 independently received both changed sharp facts at versions 1 and 2, received 317 origins and sealed at version 26. Repeating all 96 signed port and diagonal-blade settings with matched draws gave identical raw and corrected detector copies at observer 3 across all three preparations. These are reruns of the registered native detector, with held initial ballots and an exterior perturbation. The control demonstrates how equal signed circulations at the two ends can arise from a nearby repair that has no effect on the tested charge reader. [Complete-sphere intervention](control.json)

## Fixed-booking charge experiment

On each larger carrier we selected the first held-code booking in native source order passing every local deformation with nonzero circulation, and the first zero-circulation control passing the same deformations with the same signed chart. Selection ignored all charge outcomes. At each named booking we used the original calibrated returned-stock detector, repeating the 96 signed settings on fresh identical stocks, 65,536 independent draws per setting. These are newly simulated measurements conditional on the named archived preparation and route. They did not occur in that receiver’s archived history. The observable compares the measured colour-to-upper weak contrast with the upper-to-lower weak contrast. It requires repeated copies of the stock. A single binary click has no fractional charge label.

| Repeated detector at one fixed booking | Charge reading in weak-gap units, simultaneous 95% interval | Launch and receiving rim |
|---|---|---|
| Level 10 marked | +0.343 [0.307, 0.379] | −1 on both |
| Level 10 quiet | +0.344 [0.309, 0.379] | 0 on both |
| Level 202 marked | +0.339 [0.305, 0.374] | +1 on both |
| Level 202 quiet | +0.338 [0.304, 0.373] | 0 on both |

Each selected rim admitted nine distinct one-face enlargements. The marked rims at the two ends shared one marked physical edge on each carrier. The Level 202 marked booking used native offsets 1,430,380,347 and 1,430,380,344. Both controls used the same signed chart as their marked arm. Each of the four fractional comparisons excludes zero, one half and one under the calibrated meter and the independent simulated draws. The calibrated native returned detector assigns the same outcome probabilities to the matched stocks for any tested winding. The original rim has an integer circulation. The finite charge response measured here is expressed in weak-gap units.

We also tried an added local filter with the same colour-sector projectors for the tested weak and held stocks. A strict write sends only upper and lower weak levels and the native port projectors, chart words and booking preserve the weak and colour subspaces. The held stock with unobserved reference has colour weight 3/5. In 4,096 fresh reads per stock the colour filter returned zero for the marked repair-formed stock on both levels; the marked held stock gave 2,388 and 2,503 colour outcomes on Levels 10 and 202 respectively. These hypotheses determine the probabilities used for the separate filter replay. The filter does not enhance the native repair or turn the held preparation into a spontaneously formed colour endpoint. [Strict birth](../../../../../experiments/joined_seam/replay.py) · [Port and chart operations](../../../coupled/make_tables.py)

The causal intervention and static seam records distinguish coexistence from a travelling winding. To establish transport of the winding, observers would need to see the enclosed flux leave the original station and arrive with the repair-formed colour endpoint, or discharge premises that prove that implication. The [static row 12 criterion](../README.md) can also be met on a stationary string endpoint with an independently established winding-to-charge relation.

## Reproduction

Use the public RER checkout with the previous safe-zone replay overlay. The complete small-sphere NPZs are included. Level 10 needs material rows, neighbours and reciprocal slots. Level 202 also needs the core mask and regional keys. The Level 13 calibration directory needs its public manifest and tables.json. To regenerate the authenticated detector binary from the RER root, run `python3 -B model/candidate_laws/reciprocal_seam/coupled/make_tables.py --rer . --repair model/candidate_laws/reciprocal_seam/coupled --out /path/to/calibration` and use its `tables.bin`. The native 320-cell intervention compiles the existing C++ kernel and scheduler. From the RER root, with NumPy, SciPy and SymPy installed, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_12.moving_endpoint.read LEVEL10_MATERIAL LEVEL202_MATERIAL LEVEL13_CALIBRATION TABLES_BIN --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_12.moving_endpoint.intervention --table TABLES_BIN --verify
~~~
