# Can the same comparison preserve a reference direction?

**Janus Normals · 1, 2a and 2b.** A second service after the [single tie experiment](RESULTS.md). The previous response failed the conditional qubit test. We keep that result. The final law remains open.

## One change

Keep the same 15 normal axes and hardware. At the third answer, when the two earlier signed replies $p,v$ are oblique, check **both** for a tie against the private pole. Neither tied gives the ordinary sign from $v$. Exactly one tied gives the sign from $h(v\times p)$, with $h=\pm1$ fixed by the service. Two ties give an independent fair sign. For the control $h=0$ use fair signs in every tie. At other answers keep the earlier rule with no published distinct predecessor. Use no angle, damping, time or fitted weight in making a decision.

This rule keeps the component along $p$. The only changes to the first service on nonzero projections of $v$ are on poles orthogonal to $p$, and the common tie also costs nothing in that component. Removing the four untied projections on the $p$ plane subtracts $(v-(p\cdot v)p)/2$ from the effective response. The two sets of four tie signs each contribute $\sqrt5/[5(a+b)]$ along $v\times p$ normalized to unit length, with $a,b$ as in the earlier calculation. Put $c=1/(a+b)=\tan(\pi/5)$. Predict the mean final verdict on request $q$ as $q\cdot R$ with
$$
 R=(v+(p\cdot v)p)/2+h c(v\times p).
$$
A repeat on $v$ now reverses with probability $1/5$ after an oblique pair. A request on $p$ has the old longitudinal mean. If the middle reply is straight, the prediction remains $R=v$ and a repeat always succeeds.

## New settlements

For each of 20 and 80 homes use 1,024 new seeds per hand. Start at $49700000+10000L+2000j$ for level $L=0,1$ and hand index $j=0,1,2$ in the order positive, negative, fair. Require all books to match between the Collider and Python in a ready order selected by seed. Require home 0 and the highest home to recover the same collection. Each author enters once. A reversal on a first repeat or after a straight middle answer rejects that exact prediction.

Separate the acute and obtuse groups. With $s=2/\sqrt5$ set $e=(v-(p\cdot v)p)/s$ and $f=(v\times p)/s$. For each of the twelve groups, test the means of $p\cdot r,e\cdot r,f\cdot r$ and $r\cdot R/|R|$ on all oblique triples and the flip fraction on requests repeating the middle axis. Here $r$ is the signed final reply. Expect $(p\cdot v)/3,s/6,hcs/3,|R|/3,1/5$. Use simultaneous two-sided 95 percent Hoeffding half-widths $\sqrt{2\log(2400)/n}$ for the signed scores and half that width with the appropriate sample count for the fractions. This uses independent draws. Report which comparisons rule out no turn, no change of the middle reply and a pure rotation in the predicted direction.

For an independent check keep the first 512 seeds per arm for calibration and predict the signed transverse mean for each class on the second 512, using only the other oblique class in the first half on the smaller sphere. The axes already account for the two class signs. Compare the three hands against a reversal of the two chiralities and against no transverse turn. For these six calibration means (three hands, two source classes) and twelve test means (both levels), take the simultaneous half-width $\sqrt{2\log(720)/n}$ on $f\cdot r$ in each sample and compare intervals. This auxiliary comparison has its own error budget. Do not select by the results.

No use of the simulator's supplied hand or a scheduler clock. The tested hand is a handedness choice in the tie rule. A single measured step cannot establish a persistent oscillation or an elapsed duration.
