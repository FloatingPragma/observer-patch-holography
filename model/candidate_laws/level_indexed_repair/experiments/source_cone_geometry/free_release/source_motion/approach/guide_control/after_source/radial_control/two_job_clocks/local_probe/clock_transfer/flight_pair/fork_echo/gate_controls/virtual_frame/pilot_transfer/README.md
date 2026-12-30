# How much can O and Y calibrate without setting their clocks together?

On the Level 202 bypass with 222 funding, O's K21 mark precedes a chain of three signed payments ending by Y's F22 mark when the source is occupied. With the source vacant, Y's **same numbered F22 mark** precedes one signed payment ending by O's K22. With 233 funding the corresponding marks are K16, F17 and K17. These are comparisons of actual local entries. They use neither a straight F–O path nor a time origin shared between stations.

Selecting the first mark that works in the two long-flight bypass preparations predicts these same marks in **all six held pairs** across the reverse, short and withheld preparations. None of the eight corresponding ring comparisons passes this fixed-mark test. This is a retrospective calibration and a held comparison within an existing archive. The two checked collar widths give the same records. [Original clocks and acquisitions](../../matched/README.md) · [Independent reader](read.py)

## What each clock actually sees

On the occupied 222 long preparation, the three transfers are O→Y, Y→F and F→Y. O sends at its own entry 73. Y receives at 47 and pays F at 48. F receives at 68 and pays Y at 71. Y receives at its own entry 51, the F22 mark. With the source vacant, Y pays O at its entry 51 after F22; O receives at 73, by K22. Matching payer and receiver tickets independently verifies each contact. K and F name the pilots paying O and Y, respectively. The grant labels 222 and 233 distinguish the original source preparations.

An interval reading survives even when the clocks vary. Normalize just O's K21–K22 interval on each preparation to one; use K16–K17 for the other funding. Write φ₁ and φ₀ for the dates of the selected Y mark relative to the earlier K mark, in their **respective** local interval units. These dates can lie outside that interval. Let T₁ be the sum of the three occupied transit times in its units and T₀ the one vacant transit in its units. The observed local ordering gives

$$
T_1 < \phi_1,\qquad T_0 < 1-\phi_0,\qquad T_1+T_0 < 1+(\phi_1-\phi_0).
$$

The inequalities are strict because the path includes distinct, locally ordered entries. The pure ordering comparison requires no rate or synchronization assumption. Transferring the date of that **one mark** across preparations gives a bound of one local interval on the sum. If the dates can differ by at most ε interval units, the corresponding bound is 1+ε. This comparison allows different travel times on all four contacts. The experiment identifies which marks support it. It does not measure ε.

## The full calibration when both clocks run steadily

For the conditional clock description fix O's K marks at the positive integers in its own unit. Put Y's F marks at *j* + *p*, with the same unknown phase *p* across the 32 preparations. This assumes equal, constant periods in that unit. Now suppose every signed contact takes the same positive duration *d*. The occupied three-payment path requires *3d − 1 < p*. The vacant one-payment path requires *p < −d*. Consequently the **exact joint calibration** is

$$
0<d<\tfrac14,\qquad 3d-1<p<-d.
$$

No numerical phase for Y enters the fit, and the third pilot is unnecessary. The archive admits **every interior point**. For each of the 32 histories the reader constructs weak dates at the three vertices (d,p) = (0,−1), (0,0), (¼,−¼), and strict dates at an interior point. The constraints on the finite event dates, pilot phase and propagation time are linear. Any interior point is a convex combination giving positive weight to the strict assignment and the rest to weak vertices, hence all locally ordered events can have strictly increasing dates. The raw paths exclude both sloping boundaries; positive duration excludes the remaining edge. [Earlier calibration with three fixed pilot settings](../README.md)

**Failing timing control.** With only O's clock enrolled, the exact range on each preparation is 0 < *d* < ½. Two real successive transfers fit inside one K interval in every preparation; weak endpoint assignments and a strict interior assignment cover the whole open range. Even with both steady clocks enrolled, *d* = ⅜ fits every holding separately, with *p* = −½ vacant and *p* = +½ occupied. It fails under any common phase. A drift greater than half an interval would therefore be required for this duration. The records still admit both 1/64 and 1/8 with *p* = −¼. Neither a straight F–O distance nor a gravitational propagation delay follows from this calibration. [Alternative geometries and the work ruler](../README.md)

Run `python3 -IBS read.py` in this directory. The reader uses the standard library, the prior signed books and their public parsing functions. It checks 173,836 events and 86,854 paired transfers and prints the identified payer and recipient entries for each selected mark.
