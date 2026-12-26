# How many private comparisons does a two-input question need?

**Three suffice. Two cannot give the same four-way response in the native sign model.** On eighty homes a score read from delivered labels separates the new comparison from every rule allowed just one private sign on each input. A detector programmed from the entire second direction has the same probabilities. Neither device stores a repeatable joint outcome in two fresh directions.

This experiment extends [Janus Balance](README.md) at a single home. Janus is the reference candidate and the final law is open. The two directions are private inputs of one device. The result gives no evidence of an entangled preparation or of a measurement made at a distance.

[Plan](JOINT_PLAN.md) · [Detector](joint.py) · [Runs](joint_trial.py) · [Records](joint.json) · [Exact checks](test_joint.py)

## 2a · What the detector must report

Supply two ports $p,q$. Select an orientation frame of four native turns $R_i$ consisting of the identity and three commuting half turns. Five such frames exist. Use the first in the stated order. The three nontrivial axes are mutually perpendicular. In that frame the four matrices are diagonal with determinant one and sum zero. For any native port the four images form two opposite pairs.

Require equal frequencies on uniformly mixed inputs. For label $i$ compare $p$ with $R_iq$. Demand invariance under the same proper icosahedral rotation of both arguments and a response affine in each of the two single-input mean directions, independently mixed. These are specifications for the instrument. A simultaneous turn fixes no linear term and the only invariant bilinear form is a multiple of the dot product. Indeed its matrix commutes with every fifth turn and therefore preserves every vertex axis. These nonorthogonal axes span the space and force a scalar matrix. Exclude label $i$ on a match $p=R_iq$. This fixes the law of the requested comparison,

$$
\Pr(i\mid p,q)=\frac{1-p\cdot R_i q}{4}.
$$

The four expressions are nonnegative and sum to one. In the single-input Pauli description, independent preparations span the Hermitian product space. In the common half-turn frame the effects are therefore uniquely

$$
B_i=\tfrac14\left(I\otimes I-\sum_{a=1}^3(R_i)_{aa}\,\sigma_a\otimes\sigma_a\right).
$$

The [matrix check](test_joint.py) verifies four orthogonal rank-one projectors adding to the identity. This is the Bell basis measurement table on product inputs. It does not specify the state after the question. The privately selected program below illustrates why a fit to this table alone cannot certify the mechanism.

## 1 · What the private signs permit

### One sign from each input

Allow arbitrary private randomness independent of the two ports. A query returns just the sign against one chosen native axis. Even allowing the second query to depend on the first answer, conditioned on the two answers and the private choices the two independently uniform input ports are uniform in their respective hemispheres. An unread input has mean zero. A signed hemisphere has mean $\pm H u/6$ on its unit axis $u$, where $H=1+\sqrt5$ by the [six-axis identity](../janus/MEASUREMENTS.md#the-full-page).

Consequently every label selection has mean score

$$
\mathbb E[-p\cdot R_i q]\le (H/6)^2=0.2908927\ldots .
$$

Equality is attainable. Ask both inputs about the same axis. Choose the identity for opposite signs and a frame turn reversing the axis for like signs. The score for the requested comparison instead averages to $1/3$. The constant part cancels when summed over the four turns, and each squared projection averages to $1/3$ by icosahedral symmetry. Spending both queries on one input leaves the other unknown.

### A sharp bound on visibility

One can ask a stronger question. Require the exact table with $p\cdot R_i q$ multiplied by a common contrast $\nu$ between zero and one. The largest possible contrast with one sign each is $H/6$. The score alone would permit $3(H/6)^2$.

Let $S_{pu}$ denote the sign on input $p$ against one of six axis representatives $u$. Its restriction to the representatives is invertible since $(S-I)^2=5I$. A leaf of a two-query decision tree is a nonnegative multiple of the product of two sign indicators. The absolute coefficient of its part odd in both inputs is at most its constant term. This holds leaf by leaf for adaptive trees as well. In the odd sector the coefficients for a specified label are unique. Since $\sum_u S_{pu}u=Hp$, they are

$$
C_i(u,v)=-\frac{\nu}{4H^2}u\cdot R_i v .
$$

Their absolute sum is $6\nu/(4H)$ and cannot exceed $1/4$. At equality choose the axis pair with mass $m_{uv}=\sum_i|C_i(u,v)|$. For sign product $s$ choose the label with probability $(|C_i|+sC_i)/m_{uv}$. These probabilities sum to one since $\sum_i R_i=0$. The exact check reconstructs the table at equality for all 144 pairs. A procedure that spends both queries on one input contributes nothing odd in both.

### One more sign

The task is to select a signed axis $w$ facing $q$ with the Janus axis probabilities, without knowing $q$. Two methods use different numbers of comparisons.

- Pick one of six axes uniformly and orient it with the sign from $q$. The chance of $w=q$ is $1/6$.
- Pick two distinct axes uniformly. The two signs restrict $q$ to a cell of two or four vertices. In either case exactly two members of that cell have positive dot product with every member. Pick one of those two uniformly. For fixed axes each of the four possible sign pairs selects a member of its own cell. Averaging over the twelve inputs gives hit probability $4/12$. Rotation symmetry makes this the probability for every input.

The fifth-turn symmetry about $q$ makes the five other probabilities equal. The [single-input erasure condition](DERIVATION.md) fixes the Janus hit probability $h=(\sqrt5-1)/4$. Use the second method with probability $6h-1$. This gives exactly $\Pr(w\mid q)=q\cdot w/H$ for the six positive vertices. The detector reuses the supplied erasure criterion. The repair does not force that criterion here.

Pick a uniform frame turn. Ask the first input for the sign against the turned $w$. Post whichever of the two opposite images points away from $p$, reporting the index of the corresponding turn. For fixed $w$, label $i$ can be selected from two of the four choices if $p\cdot R_iw<0$ and none otherwise. Averaging the hemisphere signs by the same six-axis identity gives exactly the target probability. Only the two signs from $q$ and one from $p$ can reach this decision. The bit used to mask the answer is independent. The worst-case private sign count is minimal in the specified class.

### Complete pages and the next question

For either device the public question is the registered comparison. The reply tag is $(i,+1)$. Two equal signs travel on port $i$, followed by the returned product. The common sign is fair even conditioned on the tag and both inputs. Neither the sampled axes nor the number of private questions is reported. The programmed control instead uses the original [Balance law](law.py) with four sharp outlets towards $-R_i q$ at half strength. This control uses the complete second address to supply the setting. Equivalence concerns the delivered records with the same public request. A log disclosing that address would change the comparison.

For the next question the signed tag gives the new first direction $p'=i$. Supply the second direction $q'=-R_i p'$. This deliberately maximizes the chance of repeating $i$. It gives exactly $1/2$. Every fresh pair of native input directions and every mixture of such pairs has repeat probability at most $1/2$, even with a preparation depending on the previous answer. This uses the same fixed detector on the new pair with independent tickets. Copying an old answer would evade this restriction. All subsequent requests use ordinary Balance sharp questions. Conditional on the tag these future responses contain no additional information about the original inputs.

## 2b · Shared readings on settled spheres

Use a complete, separately permuted cycle of the 144 input pairs at each author. The [preparation schedule](joint_trial.py) is unavailable to the detector except through its input ports. The programmed arm sees the second direction directly. Observers 0 and 19 on twenty homes and 0 and 79 on eighty each recover the first tags from their own origin receipts. All copies agreed. The direct peer reads the second label on its next delivery. Join the settings for scoring only after decoding the labels. The public question, memory and timing of delivery are the same in both arms. The work schedules gave identical books at the first booking of each size and arm. The [coverage argument](README.md) applies because all choices at a given local count are fixed by prior pages and the indexed draws.

| Homes | Procedure | Tags | Mean score | Repeat frequency |
| ---: | --- | ---: | ---: | ---: |
| 20 | Three signs | 2,880 | 0.34268 ± 0.06330 | 0.50451 ± 0.03165 |
| 20 | Programmed | 2,880 | 0.33332 ± 0.06330 | 0.50243 ± 0.03165 |
| 80 | Three signs | 11,520 | 0.33342 ± 0.03165 | 0.50972 ± 0.01583 |
| 80 | Programmed | 11,520 | 0.33507 ± 0.03165 | 0.49913 ± 0.01583 |

Under independent ideal draws conditional on the settings, use simultaneous Hoeffding radii $\sqrt{2\log(320)/N}$ for the bounded scores and half as much for the repeat indicators. The union over eight statistics costs at most five percent. The seeds are deterministic replays. The one-sign score bound is for a common detector denied the assignment, without across-trial learning or side information. The twenty-home intervals overlap the bound. Both eighty-home lower endpoints exceed it. The two devices remain tied at this resolution. The exact proof for the complete table rules out every one-sign-per-input realization in the class.

The comparison addresses one joint measurement on a supplied pair. [A further test](RELATION.md) asks what can be recovered by storing a turn. The full composite effect domain and degenerate conditioning remain open.

## Replay

~~~sh
python -B -m model.candidate_laws.janus_balance.joint_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_joint.py
~~~
