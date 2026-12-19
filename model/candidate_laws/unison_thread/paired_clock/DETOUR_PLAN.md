# Is the activation at 244 an arrival detector?

**1 · 2a · 2b.** After the [first three-bit comparison](RELAY_PLAN.md)
we computed a prediction using the earlier close and the longer
contact past of 244. It admits another path from the same 164
double. Test that calculation on complete settlements.

In pp enumerate the previous three comparisons followed in the
bit address by 88–244. Expect 0110 and 0111 to give the arrival
and an active sign. Expect 0100 to give a sign without arrival,
as the release goes to 88. The 0101 case should retain the load.
All other cells should have neither arrival nor activation.

For pm and blank enumerate 164–232, 232–304, 304–307, 88–304,
88–244 and 164–244 in that address order. Expect just 110010
to give an active read at 244. It takes the detour
164 → 232 → 304 → 88 → 244 → 164 on write 71. Expect no hit
at 247 from 244. A one always denotes the higher endpoint winning.
The signs themselves remain random.

As before, use the same prior history for each arm and sort only
the stated fresh pairs on 71. Use both complete executions, verify
the reports at 0, 319, 172, 164, 244 and 247 and compare both
endpoint words of each implicated contact. Check the full causal
past for interfering loads. Do not select on the outcome or stop.
These 144 controlled executions test exact conditional predictions
on one chosen L2 preparation. They do not measure a population
frequency or the speed of an optical signal.
