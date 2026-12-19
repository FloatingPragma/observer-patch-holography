# Can receivers match locations without common detector errors?

The [first electric reader](LOCATE_PLAN.md) gave 461 best
matches and 34 unique confidence sets after 91 reports. It
had a template with shared detector draws. Here both receivers
get noisy responses. Check the matching with a second instrument.

## 1 · Independent measurements

Keep L2-4286093 and the four [pulse settings](FRONT_PLAN.md).
Use the same 64 fresh runs as bank A and make 64 further full
runs per law as bank B. Use detector streams [4286093, 939, j]
with j from 64 to 127 on B, cycling through the same four settings
as A. Keep openings, hands and transactions unchanged per setting.
Check all deliveries and count each common field once. The banks
share the initial conditions and interventions. Each contains
sixteen repetitions per setting.

## 2a · What reaches 0 and 319

Take the delivered observations at 0 in A and 319 in B.
Within each bank form the response to both pulses minus each
separate response plus the original mean. Use the four loop
channels at every corner, counted once each. Keep the 480
electric records hidden. Use independent random permutations
of the 162 corner records in A and B. Give the matcher just
the anonymous responses, with common preparation labels,
local report alignment and loop channel convention. No calibrated
template, layout, electric reading or address. Require a bijection.

For each possible match use the squared difference divided by
1.5. Under the true correspondence the independent Gaussian meter
calibration gives a chi-square variable with four degrees of
freedom per report. At 91 reports keep edges below the upper
0.01/162 tail cutoff. Preserve all bijections on these edges,
including ambiguity. Find the edges which occur in a complete
matching. Score the actual correspondence after decoding.
Also report nearest choices without requiring a bijection and
the shorter prefixes of 6 and 46 reports for comparison.
Apply the 1% family statement only at 91 reports. On that window
rotate the four settings in B by one slot as a control.

## 2b · An independent comparison

When a unique map is available, expose just the grouping of the
two corner measurements on each anonymous electric contact.
Test whether it matches all 480 contacts. Also compare the
sets of three contacts in each home's reports. This grouping
is supplied. Withhold the electric readings from all these steps.
Then predict equality of the electric double differences across
the two banks in the declared lower-end convention.
Compare the joint squared residual divided by 1.5 with chi-square
on 480 times 91 components, keeping a two-sided 0.001 allowance.
As a control move all B electric profiles forward one place in
the shuffled list. Check the labels independently of this score.

Power planning uses the original paired loop measurements.
At this repeat count roughly ten false pairs could pass the
91-report test individually. A cycle could leave two different
assignments possible. This tests matching under the same field
preparation. It gives no independent measurement of physical
length, time or the dimension of space.
