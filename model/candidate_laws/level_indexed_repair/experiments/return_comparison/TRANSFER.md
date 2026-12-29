# Do the neighbours share a repeating contact interval?

None of the three rings found in the [survey](survey.json) passed
the [circulation test](MATCH.md). Their local streaks frequently
repeat twelve mechanical entries exactly. Here is a different,
retrospective question about those same observers.

Start at any six local cuts with both conditions below.

* Each station has just seen two identical blocks of twelve
  consecutive mechanical entries. A block has two issues and two
  receipts on each of its three contacts. The cyclic order of the
  bursts is the one selected by the survey.
* For every internal directed edge, issues up to the cut at its
  sender match receipts up to the cut at its receiver. Check this
  at the beginning of the first block too. Allow independent
  offsets at the stations. Do not equate opening dates.

Try every cut. Freeze a forecast after the two blocks. First,
predict that each station repeats the local order for one more.
Second, use only its two ring neighbours' next blocks to infer
its internal ticket counts. Score the actual third block and the
joint repeat. Retain every false prediction. Count overlapping
cuts as comparisons of the same records. The survey already used
local streak lengths, so this is a search for a finite joint
interval, not a population test.

For an independent check, use a fresh opening seed 1478 on the
same three levels with ordinary stock four and the alternating
three and one setting. Keep all original labels. Test the same
sets of physical stations and report empty enrolments. Also test
each adjacent pair by itself. A clock comparison could survive
without a circulating disturbance. Equal physical duration
requires a separate calibration.
