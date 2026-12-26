# Can an observer keep the record and still use the clock?

**Reading one earlier label rules out a common turn on the original first hand.** Pooling the label gave a stationary reference. The same observer can recover the label from two deliveries. Keeping it requires one bit of conditional uncertainty in the ordinary reset to preserve both the reference score and the turn. The opening comparison already supplies such a bit.

[Plan](TAG_PLAN.md) · [Second plan](REUSE_PLAN.md) · [Service](reversal.py) · [Reader](tag.py) · [Setting counts](tag.json) · [Opening counts](reuse.json) · [Exact tests](test_tag.py) · [Private comparison](test_reuse.py)

This tests the second input of the experimental Janus Balance detector. Janus is the reference candidate and the final law is unknown. The [first clock calculation](REVERSAL.md) applies to the grouping used there. Here we test a stronger identification on an algebra that also retains earlier public labels. OPH-09 remains partial.

## 2a · What the observer can rule out

Name the opening turn $R$, first question $Rk$ and first sign $-d$. A direct neighbour receives the opening turn and first question and recovers $k=R^{-1}(Rk)$, either 4 or 5. On the second reset it reads question $j$ and sign $y$. In the original calibration $j$ is uniform on 4 and 5, chosen independently. The conditional matrix with rows $k$, columns $j$ and entries $\mathbb E[dy\mid d,k,j]$ is

$$
M_d=\begin{pmatrix}1&g\\g&1\end{pmatrix},
\qquad g=1/\sqrt5.
$$

This follows by summing the native switch probabilities on input $d u_k$. Its determinant is $4/5$.

Suppose a reference gives those readings. Suppose its modular step fixes the earlier record projections and acts on the second spin by **one nonidentity rotation at fixed sign**. For a record projection $P$ selecting $d,k$ and a spin observable $B$, stationarity gives

$$
\langle PB\rangle=\langle P\,\sigma_t(B)\rangle.
$$

Indeed conjugation by the imaginary power of a faithful density preserves its trace pairing with the density. A qubit mean vector invariant under a nonidentity rotation lies on its axis. Every row must therefore be proportional to the same two projections of that axis. This requires rank at most one, even with other correlated registers. The argument uses a common action on the spin subalgebra, the same reference for each question and commuting classical labels. It does not require the two conditional spin states to be faithful. A separate rotation for every label, a projection that moves, or a reference on a smaller algebra changes the test.

The [original runs](reference_signs.json) reproduce both hashes and both pooled sign histograms. For each sign the lower bound on the determinant uses the product of the two lower diagonal endpoints less the product of the two upper off-diagonal endpoints. All endpoints are positive.

| Homes | Lower bound at $d=-1$ | Lower bound at $d=1$ |
| ---: | ---: | ---: |
| 20 | 0.1094 | 0.1943 |
| 80 | 0.4811 | 0.4635 |

## 1 · What the repair needs

Let $m=(u_4+u_5)/2$, $s=|m|^2=(1+g)/2$ and $v=1-s$. Retain the original pooled score $s$ for uniform sharp questions 4 and 5. Among signed native directions the largest projection on $m$ is $s$, attained only by 4 and 5 after removing $d$. Thus every ordinary mixture giving that average must use only those two directions, even after conditioning on earlier records. This is an exact requirement on the proposed law. The empirical intervals alone permit smaller scores.

A common rotation about $m$ at fixed $d$ leaves the conditional vector stationary only when the component along $u_4-u_5$ vanishes. At every earlier public history of positive probability the two directions must therefore be equally likely. Conversely their fair mixture gives $d m$, invariant under the rotation for every spin question. With the earlier labels classical, assigning this spin density in each block realizes the corresponding modular step of magnitude $\arccos(-3/5)/(2\operatorname{atanh}\sqrt{s})$, with orientation set by $d$. The bit is conditional entropy of the reset direction given the public record. The argument gives no lower bound of one *new* random draw.

In the fresh control use a fair private choice. In the second experiment keep the answer $b$ to the first input in the [opening detector](joint.py). For fixed input and aim the four candidate directions form two opposite pairs. Within each pair, either draw posts the same turn and the answers $b$ are opposite. Multiplying $b$ by the independent orientation sign gives the public sign $x$. Even given the posted turn and $x$, the two values of $b$ have equal weight. The [enumeration](test_reuse.py) checks every input and aim. Until the second reset the only new use of $b$ is to save the chosen direction. Later intervening questions use separate tickets. The earlier public transcript therefore leaves this sign fair under the ideal draw law.

Use 4 for positive $b$, 5 otherwise. Compare with choosing by the home's **public** $x$. Both can preserve the pooled score. Only the private choice is still fair given the opening. The rule retains one comparison inside the device. It adds no pulse, random draw or comparison. If that bit becomes readable before use, the stationarity claim for the enlarged algebra no longer follows.

## 2a · A withheld change of question

On receipt of the first neighbour's negative opening sign change the question about 0 then 1. Otherwise leave it alone. The opening sign used as a trigger belongs to the neighbour. The sign used to predict the reset in the second test belongs to the home. The sharp settings keep their tags. For the original preparation split on $k=j$. For the second test split on agreement of $j$ with the direction predicted by the home's $x$.

For a reset selected by the visible label the predicted means on a match and a mismatch are $s\pm v$ before the turn and $s\mp3v/5$ afterwards. The two directions have a common component $m$ and opposite perpendicular components with squared length $v$. The turn multiplies their perpendicular overlap by its cosine $-3/5$. For a hidden fair choice both means are $s$. The exact checks sum the implemented switch probabilities separately, for either sign and both orders of the turn.

| Homes | Choice | Plain match | Plain mismatch | Turned match | Turned mismatch | Pooled plain | Pooled turned |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | Earlier setting | 1 | .38726 | .55102 | .90476 | .70407 | .73099 |
| 80 | Earlier setting | 1 | .42736 | .54825 | .85923 | .71804 | .70364 |
| 20 | Fresh private | .69686 | .72635 | .69094 | .71386 | .71184 | .70340 |
| 80 | Fresh private | .72197 | .73531 | .72420 | .71052 | .72857 | .71731 |
| 20 | Opening comparison | .76026 | .71336 | .72945 | .76391 | .73671 | .74681 |
| 80 | Opening comparison | .73009 | .72241 | .74041 | .71404 | .72622 | .72754 |
| 20 | Public control | 1 | .46578 | .58478 | .89018 | .73792 | .74046 |
| 80 | Public control | 1 | .46587 | .54972 | .89078 | .73270 | .72018 |

Each row uses 120 complete releases. Test the first 40 means, including the 16 retrospective cells, with simultaneous 95 percent radii $\sqrt{2\log(1600)/N}$. Test the 24 opening means separately with $\sqrt{2\log(960)/N}$. Here $N$ counts sign products in the cell. Condition on the opening packets for the new experiments. This fixes the shared triggers. Within each split also condition on the match indicators. The remaining draws are independent across homes under the ideal ticket law. For the pooled test leave the matches random. For the original split condition on $d,k,j$. The seeds supply deterministic replays. The bounds cover each planned family separately.

Every predicted mean is inside its interval. At 80 homes the turned match intervals for the earlier setting and fresh private choice are disjoint, as are the original plain and turned match intervals. At 20 homes the turned intervals across preparations overlap. In the opening test each plain split excludes the opposite forecast at both sizes. All pooled intervals allow the common value. The private and fresh signs have the same predicted law on the delivered records. Replaying a shared seed checks the implementation only.

## 2b · Shared readings and limits

Observers 0 and the last home agree on the opening list for every release. For each source use the same direct neighbour's copies for both later questions. The [audit](reversal_trial.py) checks every delivery and terminal receipt. The first release in each group gives identical books under all three orders. The two plans specify the seeds, preparation and schedule. The receipts give the SHA-256 of concatenated book digests, then counts of negative and positive products. For the original books the order is $d=-1,1$ then $k,j=4,5$ in row order. For the fresh books it is plain then turned, match first.

This identifies the stationary reference for one local instrument in the stated class. A stationary distribution alone would also fit a device whose setting changes on command. The experiment leaves open the autonomous generator, a shared reference for both hands and the separate clock of a field in a ball. No proper duration, gravity or mass is inferred.

## Replay

~~~sh
python -B -m model.candidate_laws.janus_balance.tag
python -B -m model.candidate_laws.janus_balance.tag --reuse
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_tag.py model/candidate_laws/janus_balance/test_reuse.py
~~~
