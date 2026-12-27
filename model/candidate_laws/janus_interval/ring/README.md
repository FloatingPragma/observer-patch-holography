# Can local comparisons give the field step on the sphere?

**Yes, for a classical field with a particular balance rule.** From the first changes in the questions, observers predicted 32,640 subsequent ring readings exactly. With those readings withheld, the wave also predicted which angular replies were impossible. Returning each report unmixed contradicted 498 answers. Ordinary averaging contradicted 419.

This is an extension of the [shared hand in Janus Interval](../turn/SHARED.md). Janus remains the reference candidate. The final law is open. The extension adds communication and an explicit temporary turn of the detector. It recovers the [finite field equation](../../../../flagship/from_observer_consensus_to_standard_physics.tex#L944-L997) on the rings of the same chart. Its [fluctuations fail the quiet state test](MEMORY.md). No proper duration, action unit, bulk dimension or particle identification follows.

[Plan](PLAN.md) · [Local operation](law.py) · [Reader](reader.py) · [Trials](trial.py) · [Receipts](results.json) · [Tests](test_ring.py)

The [source experiment](SOURCE.md) identifies the response to changing a local report separately from the launch. The participants recover all 120 ring connections and predict 13,440 held totals.

The [test of operator order](ORDER.md) rules out interpreting two interventions as one initial source. A [single preparation](PRIME.md) supports a consistent response at three different launch times. A [lower bound](BOUND.md) limits any preparation with bounded local variance and a fixed range of correlations.

A [second exchange](TWICE.md) reduces the error in relative modal power and costs an observation. A [general construction](ENVELOPE.md) bounds how many such exchanges would be sufficient on a specified interval.

The [fourth moment test](FOURTH.md) rejects the proposed scalar commutator together with the recorded moments of linear combinations. The failure occurs on every adjacent ring pair on eighty homes in both revised preparations, even though their second moments pass.

## 1 · Substrate

### Why go beyond the shared hand?

Fix all opening products. In the [earlier angular experiment](../turn/SHARED.md) these determine which contacts reverse throughout the settlement. Let $d_i,d_j$ count reversals through the two readings and $w$ count those on the shared contact up through both readings, zero for non-neighbours. Consider distinct authors and the ideal independent draws. With $F$ the slot contrast and $\lambda_a=(1+5\exp(2\pi i a/5))/6$,

$$
\mathbb E F_i=\lambda_1^{d_i},\quad
\mathbb E F_iF_j=\lambda_1^{d_i+d_j-2w}\lambda_2^w,\quad
\mathbb E F_i\overline{F_j}=\lambda_1^{d_i}\overline{\lambda_1}^{d_j}|\lambda_1|^{-2w}.
$$

Indeed the two stars together form a forest on either chart. There are no triangles or quadrilaterals. Root each component and expose the six possible unoriented axes along it. Each new axis differs from its parent independently with probability $5/6$. A shared move contributes twice to the sum of phases and cancels in the difference. Given the moves, the relative slot law at each end is independent of its absolute axis. These facts give the formulas and independence of the two slot readings beyond one contact. The [enumeration](test_ring.py) checks both ways the stars can meet. This restriction applies to these contrasts at fixed opening products. Mixing openings, changing the intervention or reading copied histories can give correlations at longer range.

### One local choice

Keep the supplied cyclic order of the three contacts. Each contact separates two rings on the [reconstructed surface](../turn/SURVEY.md). At a ring with $n$ incident seams, require a real linear operation on the incoming reports. Treat the seams alike under permutations. Preserve the sum and the sum of squares. A matrix invariant under permutations has constant diagonal and constant off-diagonal entries. Preserving the sum fixes its eigenvalue on constant inputs to one. On the zero-sum subspace the eigenvalue must be $+1$ or $-1$. There are just two choices in this class.

* Return the inputs to their senders.
* Reflect about the mean. If the incoming list is $v$ and its mean is $x$, send $2x-v_j$ back along seam $j$.

The average of the two directions of each such exchange is then the same $x$ on every seam of the ring. The difference is retained. The hypotheses on the operation are design choices. In particular, conservation of the sum of squares is an extra constraint.

### What the cells actually send

For the directed contact from home $i$ to home $j$, continue at $j$ by taking the slot after $i$. The resulting cycle names the ring on this side. Reversing the contact gives the other ring. Supply only the cyclic slots, reverse slots and valences to each local device.

At reply one each home compares its three questions with its own opening questions. The sign of the dot product in each slot is a unit report entering that slot's ring from the opposite ring. Opposite directions have separate reports. Under fresh uniform questions the signs are independently fair even given the opening. The copied openings alone omit them.

By receipt two each home knows two entries of each of its three rings. For two successive replies it passes one entry from each side along the ring. Each home then has six entries. On a pentagon the two furthest entries coincide and it counts that seam once. Each home applies the local operation. Both sides of a contact have both totals and can duplicate the exchange. They repeat the relays with the new reports. No home visits all the books.

The first mean is available at receipt four. Later means arrive every two local receipts, through six or twelve. The last receipt has no reply. After $k$ exchanges every report has denominator dividing $15^k$ because the two coefficients $2/n$ are $2/5$ and $1/3$. The scaled magnitude is at most $45^k$ by the triangle inequality. From reply two each of six integers per word uses one native port and a sign per base-twelve digit, with a common width set by the bound. The [transmitter](../../janus/network.py) sends the additional pulses on all three contacts. The experiment uses 2,160 extra pulses per twenty-home release and 54,720 per eighty-home release. The precision cost increases with the length of the history.

The ordinary coverage rule still stops delivery. Every new word depends only on local memory and already committed words. Induction on the length of each prefix fixes all the words for every schedule. The [audit](trial.py) checks every delivery and first copy and repeats the first reflection launch under all three orders. The extra pulses are bundled in the same version. Equal numbers of versions need not cost equal physical time.

## 2a · Observer measurements and effective fields

Write $x_f(0)$ for the mean leaving ring $f$ at launch and $x_f(1)$ for the mean arriving. Either is available to the ring members by comparing the first two words. Thereafter $x_f(t)$ is the new incoming mean. The sum returned by $f$ at the previous comparison is $n_f x_f(t-1)$. Summing the reflected reports arriving at $f$ gives

$$
n_f x_f(t+1)=2\sum_{g\sim f}x_g(t)-n_f x_f(t-1).
$$

Thus with the paper's area convention $A_f=n_f/6$,

$$
A_f\,[x_f(t+1)-2x_f(t)+x_f(t-1)]
  =\tfrac13\sum_{g\sim f}[x_g(t)-x_f(t)].
$$

This fixes $\lambda=1/3$ within the construction, inside the paper's interval $0<\lambda<4/9$. The local operation uses neither the area nor the wave equation. All contacts participate. The two initial columns have the same area weighted sum since each directed launch is counted once in each. The uniform component stays fixed. Differences telescope around every triangular cell. The sum over directed seams of $[x_f(t+1)-x_g(t)]^2$ is constant by expanding and using the recurrence. The separate sum of squares of the directed reports is also constant.

A first response from an initial incoming mean can reach a ring $d$ seams away after $d$ further comparisons. Its coefficient is the sum over shortest paths of the products of $2/n$ at the receiving rings, strictly positive. This describes the propagator. Individual directed launches also enter the outgoing column and superpose. The [integer check](test_ring.py) constructs the full directed map independently and verifies its projection and unequal-time covariance. The step index here is the count of completed local comparisons. The area convention supplies no physical area measurement.

## 2b · Shared predictions

Thirty-two free launches per size give the following checks, counting each home at each corner it reads. Copies and repeated observations share evidence.

| Homes | Rings | Means checked at launch | Later means predicted | Disagreements |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 12 | 1,920 | 1,920 | 0 |
| 80 | 42 | 7,680 | 30,720 | 0 |

For example, on eighty homes the readers around the first pentagon are 0, 4, 12, 16 and 8. They recover its mean separately. The [predictor](reader.py) uses the chart and the launch signs for all later means. The independent measurement uses each home's own two-sided receipts. No later balance message goes into the predictor.

**Angular test.** At the first contact in its cyclic order each author takes the sign of the difference of the two ring means. At each completed comparison it adds that many places to the shared hand for one initial question only. The hand itself retains its ordinary position. Its calibration uses the opening axis and pointer, earlier products and second request axes. Withholding the first answer, the predicted input $p$ excludes the signed reply $-p$. Under the ideal draws the signed reply $r$ has probability $(1+p\cdot r)/12$. The [sum over the native poles](../test_interval.py) gives this kernel. For a fixed question $q$, the probability of a positive verdict is $(1+p\cdot q)/2$. Rotating the input changes that probability exactly when it changes the projection onto $q$.

Only eighty homes have angular tests after the launch measurement. These are replies six, eight and ten. Each entry below gives the number of contradictions followed by the number of times the proposed offset differed from the executed one.

| Executed | Readings | Reflection | Return | Averaging | No shift | Opposite |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Reflection | 7,680 | 0 / 0 | 498 / 5,269 | 419 / 4,304 | 277 / 7,634 | 764 / 7,634 |
| Return | 1,920 | 108 / 1,319 | 0 / 0 | 75 / 754 | 61 / 1,814 | 168 / 1,814 |

Ordinary averaging replaces each mean by the mean at the neighbouring rings. It is an alternative forecast. The return control is a separate execution on the first eight seeds. The three forecasts coincide at reply four. Axial hands and many oblique replies leave distinct shifts tied. Zero contradictions establishes compatibility. It gives no unique identification among all mechanisms. The [records](results.json) also check the first eight launches against the original hand.

The mean dot product $p\cdot r$ for the later reflection replies is 0.33144 against $1/3$, with simultaneous radius 0.03876. For the six groups here and two [memory groups](MEMORY.md), use $\sqrt{2\log(320)/N}$ for each mean. In the ideal ensemble the predicted input precedes the fresh uniform request and pole. The score is bounded by one in magnitude with conditional mean $1/3$. Conditional Hoeffding bounds and a union bound give 95 percent coverage, including dependence between groups. This calibration check was added after the support test. The actual seeds are deterministic replays.

## Replay

From the repository root with the [pinned environment and Collider](../README.md#replay). Python settles the local books. The [independent replay](collider.mjs) sums whole rings in the Collider chart and checks every authored word and every bundle of extra digits against the local implementation. Only Python tests the local relay schedules.

~~~sh
python -B -m model.candidate_laws.janus_interval.ring.trial
python -B -m model.candidate_laws.janus_interval.ring.memory
python -B -m model.candidate_laws.janus_interval.ring.source
python -B -m model.candidate_laws.janus_interval.ring.prepare
python -B -m model.candidate_laws.janus_interval.ring.prepare --spread
python -B -m model.candidate_laws.janus_interval.ring.fourth
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_interval/ring
node model/candidate_laws/janus_interval/turn/collider.mjs "$LDC/docs/kernel" --rings-only
~~~
