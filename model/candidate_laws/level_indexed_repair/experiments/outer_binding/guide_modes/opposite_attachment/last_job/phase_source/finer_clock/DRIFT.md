# How much can observer 195’s clock change speed?

Let S and R be 195’s intervals from its first science return to its second science return and to the reference arrival respectively. It records all three events between its own paid marks. Among the complete inter-mark periods spanning those events in one run, suppose the longest is at most K times the shortest. The shortest period may differ between the two runs. This assumption can be tested against another timing standard. The booked permission cadence alone gives no bound on K in physical time.

Write s for the bin containing the second science return and r for the later reference bin, with the first return in bin zero. The early interval S contains at least s−1 complete periods and fits inside s+1. The subsequent interval R−S contains at least r−s−1 complete periods and fits inside r+1−s. Calling a run’s shortest period one unit, the fraction S/R therefore satisfies

$$
\frac{s-1}{s-1+K(r+1-s)}
< \frac{S}{R} <
\frac{K(s+1)}{K(s+1)+r-s-1}.
$$

Both bounds are sharp for one observer's bins. For the lower endpoint, place the start near the end of bin zero and the two stops near the beginning of bin s and end of bin r. Give the s−1 intervening early periods minimum length and the subsequent r+1−s periods maximum length. Reversing these placements and choosing maximum early periods and minimum late periods approaches the upper endpoint. Only order and whole-period bounds enter. No interpolation of individual payments is needed.

For the registered bins (21, 24) on the 356-grant short release and (18, 24) on 358, a lower bound on the difference of the two S/R readings is

$$
\frac{20}{20+4K}-\frac{19K}{19K+5}.
$$

It is positive whenever $K<5/\sqrt{19}$, approximately 1.147. With uniform marks the difference exceeds 1/24. Even if the longest period is 10% longer than the shortest within each run, it exceeds 201/15799, about 0.0127. At the threshold the strict bin order still gives a positive difference, with no uniform positive margin from these bins alone. This compares two dimensionless times on the tested preparations. An independent measurement of clock variation is needed to turn the conditional margin into a physical bound. [Held forecast](PLAN.md) · [Exact arithmetic](drift.py)
