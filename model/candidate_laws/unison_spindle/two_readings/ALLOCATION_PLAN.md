# Does the measured angular response predict a neighbouring electric reading?

**2a · Observer measurements.** Test the response to a random
allocation after preparation in Unison Spindle. Use Loom as
the matched control. Homes 0 and 319 receive the same field
reports. Count each pair once. The final law has not been found.

The [quarter comparison](https://github.com/muellerberndt/universes/blob/4331218a9b962bc67769ffa2a05c26e7aa1389b8/ANGULAR.md)
uses real loop reports and the calibrated potential. Here a
random sign changes an actual allocation. Use the imaginary
reports and, separately, electric reports outside the allocating
contact to check the predicted effect.

## 1 · What is already known?

Use the [384 matched preparations](README.md#replay). This
is a follow-up on existing data. The first eight reports and
durations have been studied. A separate 288-start pilot showed
a response in the imaginary components. It did not use this
electric projection. Freeze the present plan before calculating
the following contrasts on the 384 starts. Use only allocations
at active report indices t from 8 through the penultimate, with
zero denoting the first. Keep every eligible comparison. Use
no condition on duration beyond needing the next report.

## The selected comparisons

At a contact whose appointment is last for both ends, read
the two incoming loads. For an odd sum let σ be +1 if the
lower address wins the larger share and −1 otherwise.
This is the sign of its opening difference. The gain at that
end changes by one between the choices. Neither choice can
change whether the following report exists. Process eligible
contacts in increasing contact address at each report.
Accept a contact if no edge of either incident circuit has
already been used in this report. Reserve both full circuits.
Run the same selection separately for even totals using the
opening sign. There the sign has no allocation effect.

For a selected contact e and either incident loop j write
s for its traversal sign at e and m for the loop length.
At report t+1 write A and B for the complex triplet and
doublet reports. Set

    X = σ s (2 Im A − 3 Im B)/5
    P = (2 tan(1/18) Re A + 3 tan(1/12) Re B)/5.

For every edge l of j other than e take the opening average,
subtract the closing report and add the measured signed gain,
all at t+1. Multiply by the traversal sign of l in j and sum
over those m−1 edges. Multiply the result by σ s m/[2(m−1)]
to obtain Y. Sum X, Y and P over both loops before scoring.
Use neither electric reading of e in Y.

## Decisions

For each of X and Y on odd totals compare the signed outcome
with b times P. Use a slope b of zero and one and report the
whole surviving set over −4 to 4. The comparison asks for a
common slope in the conditional expectation over the next
random allocation and meter errors. Use the same tests at
zero alone for even totals. For the timing control on odd
totals replace the measurements in X and Y by those at t,
leaving the selecting sign unchanged, and test zero.

For a proposed slope let u be the outcome minus bP per
accepted contact. For X use λ = 0.006 and for Y use 0.003.
For the more numerous even controls use 0.0015 and 0.0008
respectively. Reject when either sign gives

    ±λ sum u − λ² sum(u²)/2 ≥ log(2000).

Use the same λ for the timing controls as for the odd tests.
There are two confidence sets and four controls. Each has
allowance 0.001. The total additional allowance is 0.006.
Require the corresponding controls to survive for a response
claim. Retain all sums and the normalizations.

**2b · Scope.** A response could establish a change in a
separate detector after the allocation on this measured
preparation. It would establish neither a physical transit
time nor a gravitational coupling. The angular calculation
and this test concern different spheres and sampling windows.
