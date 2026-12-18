# How to date the received signal

Use the [registered transmission](PLAN.md). Freeze these rules
before drawing the terminal records. They use the exploratory
comparisons described there.

Ask both early homes for each of the first twelve rates, starting
at zero. For each offered date take the largest absolute difference
from the announced sender rates over those 24 questions.
Return every date within 0.025. Report an empty set or a tie.
Do this separately for each batch, without assuming the dates
form a permutation.

At a unique date predict each of the 21 held questions by the
sender rate at that date and delay. Compare the largest discrepancy
against all six wrong dates. Also compare the early rule with a
control that records the entire negative layout in transit, then
ignores that record. Every question uses fresh samples. The cost
is in raw attempts, including preparation and transfer failures.
Group the trials by their exact branch probabilities, with the
stated rounding of the simulator.

Check both early homes again in the two longer frequency windows.
Report the freely fitted frequency, amplitude and largest fit error.
For a separate interval test allow a single sinusoid of amplitude
at most 1/2 plus a 0.05 pointwise remainder. Check this allowance
against the two-line population on each tested input. The angular
unit is radians per completed local list.
