# Can just the two homes of a link recover both response rates?

[Hinge Pairs](README.md) · [Earlier panel estimates](rates.py) · [Crossing control](CROSSING.md)

**2a and 2b · OPH-09 and OPH-11.** To compare a changing signal with a local clock we need to know which part of the transfer can be read without looking at the medium. Previously the corner means used external reports from all three neighbours. Try using only the two endpoints' own incoming words. Require two estimates separately on each side, without assuming that more repairs slow anything down. The final law remains open.

Use complete screens with (level, tree root, opening) equal to (0, 0, 14130266), (1, 12, 14130267) and (2, 7, 14130268). Repeat all three with Hinge Corners. Supply which two lanes face one another and the grouping by local arrival. Calibrate the integer gain once per screen and law from aligned differential returns on a reference release.

The controller changes opening signs by a sign per home, multiplying each side by both endpoint signs. Use all rows of a power-of-two sign table whose columns are orthogonal for any two homes within four contacts. Choose columns by greedy colouring in address order. The repair at each exposure must run in full. Give the readers no colours, signs of the controller, positions, tree, number of incident reversals, hidden words or other receivers' reports.

* Average the second external total after gain correction. Normalize by the local launch sum read across that one side. This should give three minus twice the sum of neighbouring response rates.
* Correlate each third total with the sign its receiver actually heard across the shared side on the first arrival. Normalize by the other home's launch sum. The two opposite comparisons should differ by six times the difference of the rates. The symmetric part should identify their remaining common shift under the no-four-cycle condition. Require a unique positive pair and agreement with the two other independent link estimates at each home.
* On another opening with the same repairs and a new sign per home from the low bit of the law's generator at seed plus 1000, give the collective predictor only the fitted rates and the new first reports. Require exact agreement on all external sums at arrivals 2 through 10. Compare the constant response predicted by the control and reject that explanation wherever a measured reversal should change it. Withhold the actual relation to the launch counts until scoring.

This measures a dimensionless transfer rate per complete arrival. Agreement among these rates alone cannot identify proper time, a gravitational source, a particle or the scale of a measured frequency.

## Initial failure and a fresh check

The first continuation stopped at Level 0 for both laws. The predictor formed a launch sum by taking corner zero on each of three neighbours. The receiving slot depends on the shared side. On Hinge Pairs, pilot 14130266 at home 0, this gave 9 against 8 from the three consistently transported slots. Keep this failure. Instead sum over all three slots at **one** receiver and check that all three receivers give identical totals. The separate link estimates already used all three slots at one endpoint.

Keep the same equations. Add a fresh Level 3 opening, root 5 and seed 14130269, on both laws. Score the same nine continuations. Test the old sum as a control.

## Can one contact do without the gain calibration?

An even shorter comparison should use the first two deliveries alone. The shared side returns the difference between twice the unknown mean sum and its input, with a sign known from the first report. The initial local exchange sums to zero within the home. Therefore the reply sum after sign alignment should equal $2Gh$ times the sum over all first external arrivals minus $G$ times the shared input sum. Recover both coefficients freely from a change of exposure. Supply neither the gain $G$ nor the response $h$.

Choose colours so that the three neighbours of any home have distinct colours. Adjacent homes need not have different colours. Greedy order needs at most seven colours. Use four exposures, with one constant row and three rows from the bits of the colour as signs. Every three distinct columns are independent since no three vertices of a cube are collinear. All links should then identify both endpoint rates and the same gain. For just one selected link try two exposures by reversing one outside neighbour at each end. On a graph with no triangles these two changes can be simultaneous.

Use the same four (level, root) settings and fresh seeds 14130270 through 14130273, respectively, on both laws. Select the first side in home order for the two-exposure control. Check every contact's measured coefficients against all four rows. With no change of exposure require a failure of identification. Use a held opening at seed plus 1000 for the sign mask as before. Require all nine later sums predicted from the first delivery. Test an independent formula for the rate from just one exposure when the measured gain is available.

## One ordinary release

Try removing the changes to the opening entirely. On the five sides around any original corner, at least one home must hear opposite signs from its two neighbours on the ring. At such a home compare two replies at different input sums to determine the gain. Allow all contacts to use that common gain and just their own two deliveries. Require the three estimates for every home to agree. Supply contact and arrival matching but no launch values or gains. Predict the next eight totals per home before checking the gain and the relation between the recovered rates and the first receipts.

Use Levels 0 through 3 with roots 0, 12, 7 and 5, openings 14130274 through 14130277, and reverse tree priority on odd levels. Repeat with Hinge Corners. Check for a separate calibration at every original corner on every screen. Reject inconsistent replies and preserve the ambiguity at a single station with three equal inputs. Check the same single-release estimates against the four-exposure reader on its first unaltered preparation.
