# Can a shared reference use the original answers?

**Janus Normals · nearest orientation · 2a and 2b.** Run the same [ordinary rule](COUNT.md). The [first test](RATE_PLAN.md) changes two signs together in the analysis. Keep both signs untouched here. The final law remains open.

**2a · Measurement.** Set $d=1/\sqrt5$. Write $P,u,r,Q,w$ as in the first test. Ask for the same mean $dP$ of the second signed direction at each fixed $P,u,Q$, before and after the last turn. Test this in the four classes $P\cdot u=1,d,-1,-d$. Use only the following acceptance rules.

* For $u=\pm P$, keep $P\cdot r=d$.
* For $P\cdot u=d$, keep $P\cdot r=d$ and $r\ne u$.
* For $P\cdot u=-d$, use two local homes. Both must have oblique first and second signed directions. Read the sign of their dot product at each home. Require $|u\cdot r|=d$, both signs opposite to $\operatorname{sign}(u\cdot r)$, and either $P\cdot r=d$ or $r=\pm P$.

The respective acceptance probabilities in class order are $5(1+d)/12$, $1/3$, $5(1-d)/12$ and $5/72$. In the last class also try the ordinary positive ring alone, $P\cdot r=d$, with no witnesses. It predicts acceptance $1/3$ and the wrong mean $dP+(u+dP)/2$. Record every rejection. The witness marks are read from the final collections. They need not be available to the home during the comparison.

**2b · Shared history.** Use 4096 openings from 53000000 on 20 homes and 8192 from 53100000 on 80. Check the whole journals independently. Compare the first and last collectors and recover the same [contact chart](RELAY.md) from their records. Take the previously selected disjoint relays in order, one for each pair of local homes available, stopping when either list ends. Pair local homes in increasing address order. Use one relay on 20 homes and ten on 80. Include 8 to 0 and 4 to 12. Group only by sphere size and class. Never use a verdict to select a trial.

For each of those eight groups and both positive ring controls, predict five means.

1. Test the acceptance fraction over the whole class.
2. On accepted cases test the residual $w-dP\cdot Q$ times each of three signs. Use the signs of $P\cdot Q$, $Q\cdot F_P(u-(P\cdot u)P)$ and $Q\cdot F_P(u\times P)$, with zero at ties. Predict zero for each. For the control multiply the same signs by $Q\cdot F_P(u+dP)/2$ for the predicted conditional means. Test whether the second residual distinguishes the control from zero.
3. On the same cases test $\operatorname{sign}(Q\cdot(F_Pr-r))(w-Q\cdot r)$ against the mean of $|Q\cdot(F_Pr-r)|$. A reader preserving the individual direction gives zero. Report where this difference is resolved.

For all 50 means together use 95 percent intervals with half-width $R\sqrt{\log(2000)/(2n)}$. Use range length 1 for acceptance. For the three residuals fix the first inputs, requests and acceptance indicators. For the last contrast also fix the second directions. Each verdict score then has range length at most 2. State the independence assumptions. Keep all misses and ties. No separate inference of time between messages follows from this test.
