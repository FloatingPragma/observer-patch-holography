# How narrow is a tie in units of an observed delay?

Use the [original launch](PLAN.md) on both optical preparations.
Keep T and both its inlets. Test a direct launch with one
compensating side trip and a return via X without compensation.
For direct put that trip either before or after the section
under test. Use the same variable section on all three launches.

Insert a tree of m branches at the science station 32674310.
Each added branch should give an outward payment and one return.
At a station the selected children must use the doors immediately
before the exit back to its parent, in cyclic order. Each starts
with one resident. A single travelling surplus should visit
the chosen subtree and return before advancing. On the other
arm use a separate reference guide of 14 + 2n contacts. Its first
and last inlets stay fixed. Choose settings from the contact
chart and earlier optical traffic only.

On both collars, both preparations and both receiver priorities,
expect a tie for m = n and the arm with the smaller setting
to arrive first otherwise. Check both ends of every payment.
Use the diagonal and its two immediate neighbours. No science
credit count or grant after release tells T the answer.
Require the same results with compensation on either side.
Keep the original deposit, clearance and diverted-source checks.

The [fixed chart](guides.txt) sets k = 12. Its first row gives
24 parent and child pairs in insertion order. Use the first m.
At each node take the door immediately before the exit first
when growing the tree, then its predecessor. In operation the
last child added there is visited first. The remaining rows
are the reference walks for n = 0 through 24. They were found
by depth-first search for simple walks from C to the final inlet
in the intersection of both active collars, avoiding the optical
traffic, science, X and the final disposal. Direct uses 32674328
at science position 7 or 33358336 at position 11. Use a diverted
deposit on the return setting at the two endpoints and the middle.

**Layout correction before scoring.** The first chart failed
the predecessor-door check at branch 12. Two pending branches
could select the same first child. Entries 12, 16 and 20 then
required a second child without the first. No complete panel
was obtained. The revised chart adds one eligible edge at a time,
rechecking all doors after each addition. The 25 references,
trial counts, comparisons and inequalities are unchanged.

## 2a and 2b · Inference to test

Use just the ties at 0 and 2k and the comparisons
(2i, 2i+1) and (2i+2, 2i+1) for i from 0 to k−1.
Hold the other settings apart as tests. Let A and B be
the duration increments between endpoints on the two launches.

Consider a stationary comparison. Each arm has an arrival
coordinate independent of the other setting, in common units.
Each launch can have its own fixed offset and its own fixed
width w between the two detector thresholds. The reference
increment between endpoint guides must be common to both launches.
Allow a separate arbitrary duration for every intermediate guide.

Each pair of opposite strict readings crosses the entire width.
Thus A ≥ k w on direct and likewise on return with its own width.
The endpoint ties put each increment within its own width of
the common reference increment. This should bound B/A between
(k−1)/(k+1) and (k+1)/(k−1) for k > 1 and positive increments.
Test k ≥ 6. With a common width the upper limit should fall to
1 + 2/k. Test the necessity of the assumptions with a counterexample.
Check the [mass sensitivity](CONTRAST.md) again without supplying
a numerical time per receipt or an absolute tie error.

The comparison measures order. Whether these detector and
transfer assumptions describe a proper clock, and whether
the extensions measure the free flight of the same carrier,
are separate questions.
