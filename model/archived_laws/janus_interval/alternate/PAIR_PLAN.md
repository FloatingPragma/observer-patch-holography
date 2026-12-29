# Can the same settled rule sustain fixed rates and change the arrival of a signal?

Test the [alternate contact](README.md) of Janus Interval. Janus is the reference candidate and the final law is open. The original [fixed profile](../STATIONARY.md) and [late releases](PLAN.md) were separate experiments. This test combines the questions on one rule. The predictions below come from a binary calculation on the known chart, before any new settlement. The contacts were selected analytically.

## 1 · Which profiles survive?

Start with every binary launch on 80 homes. For nonuniform profiles, agreement at the first two updates leaves 4,094 possible profiles and 16,769,024 launches. Requiring agreement at the third leaves 73 profiles and 496 launches. Check whether each remains fixed by direct recurrence throughout settlement and by a return to the same recurrence data.

Use the earlier profile with thirty short responses, mask 0x50305035FFFFF. Check all eight surviving launches in increasing numerical order. Repeat the test on the original contact rule at exactly the same preparations. The primary evidence is from the alternate contact. Do not mix the two.

## 2a · What the receivers get to keep

For each rule, run all eight launches with seed 14820000 and no pulse. Require identical sequences of signed directions for all eight launches, at every home, including intermediate comparisons. Require the previous choice of response to remain short at 1 and long at 28 between all twelve messages from 20. First signs may distinguish launches. No later pulse enters this comparison.

## 2b · Reserve the travel in both directions

Use the same seed on each launch. In separate releases reverse one pole at position one at 67 or 33. At the opposite home report the first local product that differs from that home's own opening product. Test all sixteen directed releases per rule. Require the no-pulse product there to stay fixed. For each pulse, also check that the entire preceding receiver record agrees with the no-pulse record and a directly received product first differs at this position. These last two comparisons use matched executions.

At 67 take the disagreement of the opening product with the direct report of 65. At 33 take it with 53. Require these bits to agree. Each end must independently predict the first change at the other end. Under the alternate contact, predict position seven for agreement and nine for disagreement. Under the original contact, predict seven regardless. Withhold later records and the launch identity from the predictor. Reject the prediction on a single miss.

These are arrival positions on a supplied chart. The two positions differ by two actual local records. The test does not identify a metric or an elapsed time in seconds.
