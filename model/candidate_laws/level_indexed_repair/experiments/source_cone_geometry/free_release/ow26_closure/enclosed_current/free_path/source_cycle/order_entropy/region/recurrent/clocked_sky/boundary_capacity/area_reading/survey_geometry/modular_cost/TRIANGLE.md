# Which range readings tell the observers the entropy price?

**2a and 2b · OPH-15 and OW-26.** A single rule on three named observers recovers the reference price on every one of twelve choices of clock, outlet and partner. It uses a triangle at 17 grants and, for one shape, a second reading along one edge at two grants. All four readings come from signed local issues on a continuous bank. Every science word agrees with the comparison bank without surveys.

[Native books](triangle.json.gz) · [Measurement and minimum proof](triangle.py) · [Return clock](README.md) · [One angle on a fixed pair](WORK_ANGLE.md)

[Reading the survey without cuts](BLIND.md) recovers all the purchase boundaries from 0’s signs alone given this intervention. [The shortest restoring tests](LOCAL.md) distinguish which protocols support the comparison.

## A prediction on the first two payments

Use the Level 2 four-home aperture, seed 2026, reversed priority. After the [six warm-up grants](../../../../continuous/forecast.py), admit the 216 science purchases of [the balanced circuit](forecast.py) with prefix 7,7 and one visit per recurrent opening and buyer. The leaf making the terminal payment is $C$. Keep its outlet. The other two leaves take turns as $I$, the inside partner of 0, and $J$, the remaining observer. On each outlet compare the latest numbered issues at 0 and $I$. For an outcome with $w$ occurrences in 36 marks the [mean return on that clock](README.md#how-a-clock-measures-the-reference-price) in mean mark intervals is $36/w$.

After each science purchase let 0, 7, 33 and 65, in that order, each buy eighteen single grants. Observer $a$ counts its own issues $N_{ab}$ in the first $n$ purchases by $b$. Define the scaled squared work range
$$
 D_{ab}(n)=3n d_{ab}^2=N_{aa}+N_{bb}-N_{ab}-N_{ba}.
$$
Only the two endpoint reports enter this range. Each block restores all four last doors. The survey adds actual work and clock ticks. It preserves the science purchases selected by their registered boundaries. The two banks terminate after 222 and 15,774 grants respectively.

We chose the rule on the earlier transition census, then predicted the following continuous measurement before collecting these books. The first two purchases both end at 7, on outlets 0 then 1. On **each** mark the observers read the following.

| Partner $I$ | Six readings at 17 in order $0I,0C,0J,IC,IJ,CJ$ | $D_{IC}(2)$ | $w$ | Return in mark intervals |
|---|---|---:|---:|---:|
| 33 | 29, 28, 29, 34, 35, 34 | 3 | 2 | 18 |
| 65 | 29, 28, 29, 34, 35, 34 | 4 | 3 | 12 |

The 17-grant ranges literally coincide after assigning roles. The difference in the short reading predicts a log-price difference of $\ln(3/2)$ nats. The full 17-grant pattern occurred twelve times, six of each price. This is a fresh measurement on the same finite domain used to design the test.

## One calibration

Let $(x,y,t)=(D_{0I},D_{0C},D_{IC})$ at 17. Take the first applicable line.

| Condition | $w$ |
|---|---:|
| $t=35$ or $x=y=29$ | 10 |
| $x<y$ | 7 |
| $t=33$ or $(x,y)=(28,27)$ | 3 |
| $(x,y,t)=(29,28,34)$ and $D_{IC}(2)>3$ | 3 |
| Otherwise | 2 |

The reader knows which ray goes to the clock and which goes to the partner. It does not use their site numbers, the outlet index, the source, the order of doors or the last-door outcome. On the 17 observed triangle shapes the fourth test is needed for only one. All 432 event prices agree with reference counts measured separately from the unprobed science books.

The [finite entropy identity](RecordedFirstLaw.lean) now takes $K=\ln(36/w)$ from this survey. For every distribution on these outcomes, $\Delta H=\Delta\langle K\rangle-D(p\Vert p_*)$ relative to the balanced reference. The reading prices the measured outcome. It does not distinguish all outcomes of equal price. A new funding distribution need not have the balanced return times.

## How many readings?

Count one bilateral range at one positive integer budget as one reading. Use the same rule in the indicated roles across all twelve choices. On this domain the exact worst-case bounds are as follows.

| Allowed readings | Minimum |
|---|---:|
| Fixed list, any of the six edges | 4 |
| Adaptive list, only the triangle $0,I,C$ | 4 |
| Adaptive list, any edge | 3 |

These are bounds on released range values, independent of how many grants the laboratory spends acquiring them. In particular the last row allows a choice of the next range after seeing a previous result. Additional information such as the cyclic order at 0 is outside the test.

To verify minimality, each further block of 18 at any buyer starts again at the same doors and adds the common vector $(30,30,30,36,36,36)$ to the six scaled readings. So budget 18 carries no distinctions and budgets 1 to 17 exhaust the possibilities. Even all six ranges at any one budget leave two different prices. Grouping identical measurements and answers leaves 84 cases and 2,592 pairs of cases with different prices. Associate to each of the 102 useful range choices the set of pairs that it separates. No three such sets cover every pair.

For the adaptive test start with all cases. At depth zero the surviving cases must agree on price. At positive depth a question succeeds if each possible answer leaves cases that succeed at one less depth. The [reader](triangle.py) evaluates this recurrence exactly. With all six edges, even just budgets 17 and 2 allow depth three. The fourth observer is useful here.

The [failure of the common section price](MIXTURE.md) persists. Naming the clock and asking about a second budget gives the observers enough information to read a reference frequency. It supplies neither a proper area nor a reason for the physical entropy to count this particular pair of records.

Run `python3 -IBS triangle.py` to check both archives and the bounds. In the reference environment `python3 -IB triangle.py --acquire` repeats both continuous runs.
