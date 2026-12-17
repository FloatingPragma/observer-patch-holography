# Three field onsets recover the material turns

**2a · What the receivers can record.** On entry 1235 use the small magnetic displacement of the signed field survey on fresh copies. Record whether **any** response is present at the first field appointment. No relative slot signs or aligned bearings are needed. The independent pairs \(1\to4,5\to2,3\to6\) first respond at appointments \(2,1,2\).

**2b · What the comparison earns.** Given the open contact tree and its axis rule, these three binary answers determine all material turns up to common relabelling. A contact unit and one separate angular calibration then give all 45 material ranges. The first-stop bins also fail a direct common-speed interpretation with nonnegative local round-trip delays. A small advance suffices to fit them. This leaves the physical clock and aperture comparison open.

## Preparation and scope

This is a finite simulated follow-up on the [enrolled links](dial_window.json) of release 20261203-electric-seams-v1, campaign 20261213-v4-r13952-01, seed 2026120202, entry 1235. The recorded manifest SHA-256 is da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. [The receipt](pace_light.json) preserves that provenance. The calculation replays the bounded extract and does not require the full archive.

Take opposite banks 135YW and 246XZ. Match stops after the recorded launch and swap banks on separate preparations. Additional pairs use the same settings on new copies. At every home the three local slots are those of [the field experiment](dial_field.py), with one null slot at X. For each signed local unit link \(f\), use a blank-subtracted magnetic displacement \(A^{-1}C^\top f\) normalized per unit preparation amplitude and zero electric displacement. Read the electric response at the other end. The three applications of the registered face update use step \(1/3\). Launch, stop and fresh-copy detector are supplied. A stop counts this comparison protocol. There is no conversion of these appointments to locally elapsed modular time.

Sum the nine squared responses, or sample slot pairs uniformly and multiply the second moment by nine after blank correction. Exact zero is invariant under separate invertible linear mixing at source and receiver. The first positive block norm over the 45 pairs is always above .018. At the stated normalization, a block error strictly below .009 in Frobenius norm preserves the decisions at a .009 threshold. Unknown gain requires a corresponding lower sensitivity bound. Coherent summation of the signed responses loses every three-link prompt. This test needs coverage of the slots, even though their identities can be discarded. The observable is an ensemble response, with no claim of a single-shot noise floor.

## Why the timing bit works

Use the nine contacts 12, 23, 34, 45, 56, 3X, 2Y, 4W, 5Z. Withhold YZ. Retain the [signed calibration's](dial_space.py) rule that crossing a bond reverses orientation and matches the two transverse slots to their unique zero partners. The tree, equal steps and the rule are inputs. The actual slot pairings and signed blocks are withheld from the direction decoder.

On every three-contact tree path \(abcd\), the faces shared by end banks \(a,d\) are exactly those shared by the central slots \(ba,cd\). This is checked on all twelve paths from the bounded incidence independently of the material survey. Each such intersection contains at most one face, so the prompt block has no cancellation. Thus the outer contacts repeat an axis exactly when the end response is absent at stop one. This implication is local to this registration.

Name axes 12 and 23 by 0 and 1. The observed word gives axis 0 at 34. Axis 45 differs from both 1 and 0, and 56 repeats 0. Each fork takes the unused third direction. The eight proper assignments after fixing 12 and 23 give eight distinct range tables, so three binary answers are minimal for this open tree. Supplying loop closure would change the question. All nine other three-link responses agree. The independent stopped placement contrast between the first two homes also gives these same twelve onsets in both directions.

For a coefficient difference \(z\), put \(U=(\sum z_i)^2,\ C_0=(3|z|^2-U)/2\). In a cyclic equal-step Gram the squared range is \((1-H)C_0+HU\). Use only the [two height intervals](dial_space.json) from the earlier paired colour calibration. Each confines all squared ranges to intervals of width below .01429. The omitted YZ distance is one throughout. With the finite direction palette, all 45 forecasts agree with the [matched material survey](../../openwave/row_26/survey_marks.py) to within \(3\times10^{-14}\). Four change under its altered-port control. These are withheld comparisons in a replay of the same registration, with no claim of a new blind data collection.

## What the appointment cannot time

| First response | Pairs | Material range enclosure |
| --- | ---: | ---: |
| 1 | 30 | 1 to 1.974 |
| 2 | 14 | 2.604 to 3.404 |
| 3 | 1 | 3.932 to 3.935 |

On the four disjoint-bank comparisons from 1 and 4 to X and Y, all first stops are one. The longer arm switches sides. Exact equal times within each source row already contradict a strictly increasing length law with additive source and receiver terms, since the required receiver offset has opposite signs.

Allow one full bin of uncertainty instead. Suppose arrival at stop \(k\) means a physical delay in \((k-1,k]\) in comparable units. Average each forward and reverse delay. Arbitrary clock origins cancel, leaving \(s d_{ij}+a_i+a_j\), where \(s>0\) is inverse speed and \(a_i\) half the local sum of launch and detection costs. Write \(x=d_{1X}=d_{6W}\), \(z=d_{16}\). The two early averages are at most one, and the late average exceeds two. But \(4x^2-z^2=3H>0\). Subtraction forces \(a_X+a_W<s(z-2x)<0\). This excludes nonnegative local round-trip costs.

An unresolved finite aperture remains possible. For the simpler model \(s d-u\), the three pairs require a common advance \(u>(2x-z)/(z-x)>.0067\) appointments. The choice \(s=.515,u=.02\) fits every bin across both calibrations, checked by exact squaring. It is a compatibility witness. Separately timing launch and detection at matched smaller apertures, or bounding this advance below .0067, would discriminate that common-advance explanation. No proper light ruler follows from this test.

## Replay

From the RER root use the following commands. The [tests](pace_light_test.py) compare the closed formula against integer first-order updates on a smaller window, recheck the placement preparation and replay the receipt. [Lean](PaceLight.lean) proves the observed spine inference and delay inequalities.

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.pace_light
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib -p no:cacheprovider "$k/pace_light_test.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/PaceLight.lean")
~~~
