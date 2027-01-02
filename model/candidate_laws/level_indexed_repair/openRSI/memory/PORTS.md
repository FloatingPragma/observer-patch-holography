# Independent return controls with two separated readouts

**[Physics Commons PC-001823](https://openrsi.foundation/openrsi-physics/commons/p/PC-001823/) · 2a · proposed apparatus and finite proof.** Alice and Bob use the agreement of two signs as their visible return label. Can they bound the chance of a second return among *natural* first returns, without reading the midpoint on a continuing trial or using the scored pair of terminal settings in the controls?

For a system with **local causality at the two final readouts** they can. The test compares other pairs of settings. With a fresh random input already present in each ordinary step, the controls bound even the mean **absolute** transition error over unobserved histories. A [worked example](#a-held-out-comparison-that-can-fail) admits a classical model with exactly the desired return law and forces the two-return mass between 0.2449 and 0.25 in every compatible local model. A singlet experiment has identical controls and zero final return. The discrepancy would reject a joint classical hypothesis. It cannot isolate a failure of macrorealism.

These are predictions for a specified laboratory design. No level-indexed repair experiment is assumed to implement the two readouts, random input or quantum alternative. [Exact checks](ports.py) · [Earlier single-apparatus criterion](criterion.md)

## Which trials count?

Identify launches before any choice of test. At launch prepare the positive label n. Use two equal lags t measured on calibrated clocks, with matched trial identifiers and dates at both stations. Each station amplifies its sign to one of two macroscopically distinct, durable records. On consultation the visible label is n when Alice and Bob record equal signs on their designated settings. Use the same label and the same settings at the two dates. The other settings below are alternative tests of the terminal outputs.

For the proposed classical description let X and Y be the indicators for n at t and 2t in an uninterrupted trial. Write
$$
 p=P(X=1),\qquad J=P(X=1,Y=1),\qquad r=P(Y=1).
$$
A fresh preparation at t gives a separate one-lag probability q. The stationarity argument uses $J=p^2$ and $r\ge J$. A tolerance $\kappa$ on the deficit $p^2-J$ suffices for $r\ge p^2-\kappa$. This is the natural-arrival formulation of [Qian, contribution 9476](https://github.com/OpenRSI-Foundation/physics-commons/issues/9476). The construction here replaces the comparison between a tagged and an untouched history by a restriction on how the terminal stations may depend on one another's settings.

* **Stop.** With a concealed random decision, read X and stop at the midpoint. Destruction afterwards is allowed. Optionally read a flag Z already recorded in the ordinary history through t. Estimate $d=P(X=1,Z=0)$ on the same stopped trials. With no flag set $Z=1$ on every trial, giving $d=0$. A useful flag reduces the number of non-arrivals the controls must cover.
* **Continue.** Leave the midpoint untouched. The stopped and continuing populations must agree in distribution through that date, including their omitted histories. A flag used for conditioning must be the same sealed record on either route. Adding a detector only on selected continuations would need a separate disturbance argument.
* **Choose terminal settings.** After the ordinary evolution, deliver one local instruction to each station. Include both the control pairs below and the scored pair with known positive probabilities. Neither port may learn the pair index, whether the trial is scored, or anything else about the remote instruction beyond its own setting. For example, use independent late choices and set aside data from pairs outside the specified list. The scored setting at each port must be identical to that setting in its control pair. Keep the scored pair out of fitting, selection and tolerance calculations.
* **Keep every trial.** Preassign outputs for absences as part of the label, or include all unresolved results in worst-case error bounds. Fix pairing independently of detections. Losses and [selection by coincidence](https://arxiv.org/abs/1706.06596) can otherwise bias the comparison. Check the setting-conditioned single-port distributions and the preparation blocks. A failure can falsify a calibration. Passing does not establish local causality.

The endpoint comparison presumes that the designated instruments read the pre-existing label, with any systematic errors accounted for. The clocks, setting generators, isolation of the two stations and integrity of any retained records are physical premises. Randomizing the terminal instructions has to be independent of the incoming hidden histories and response variables. Local causality requires that, conditional on a common variable that can include the entire shared past, the joint output law factor into local response laws depending only on the respective settings. Require **one** joint model of the entire earlier history H (including X, any flag Z and any stratum S), any later input C, and the terminal hidden variables. Their joint law must be independent of the randomly chosen terminal settings. Require local factorization conditional on those pre-choice data, with the designated readout reproducing Y on the uninterrupted histories. Locality of the pooled terminal statistics alone need not survive conditioning. Separating each choice from the other port's registration outside the calibrated signal cone motivates the test. Absence of observable signalling alone is insufficient.

## Which other settings predict the scored pair?

Take an odd number L of edges, at least three. Arrange settings in a path numbered 0 to L, even vertices at Alice and odd at Bob. Only the endpoints 0 and L together score the return. **Each adjacent pair is a control.** For an odd first index, the left end of that edge belongs to Bob. The path is a list of setting pairs, with one pair chosen per trial.

In a local model, condition on the complete shared variables and sample a local sign $V_i\in\{-1,1\}$ for each setting using independent private randomness. This realizes every sampled pair distribution on one table. It does not assume independent responses across actual histories. For any fixed desired signs $s_i$ of the products on edges $i=1,\ldots,L$, put
$$
 D_i=\mathbf1\{V_{i-1}V_i\ne s_i\}.
$$
Multiplication cancels every interior sign twice. The endpoint product differs from $\prod_i s_i$ precisely when an odd number of $D_i$ are one. This is the path argument of the [Braunstein–Caves chained Bell inequality, Eq. 4.5](https://www-users.york.ac.uk/~sb54/papers/90/bcB90.pdf#page=13). The extra step here is to apply the measured error rates to the transition on the naturally arriving population.

### What can be established with ordinary launch records alone?

Allow any strata S recorded by the midpoint and preserved on continuing trials. Use the stopped data $x=P(X=1\mid S)$ within each stratum. Fix an endpoint prediction $B(S)$ and edge signs of product $2B-1$. The total error $e=\sum_i P(D_i=1\mid S)$ bounds $P(Y\ne B\mid S)$. For instance, where B is one, at least $\max(0,x-e)$ of the stratum has both returns.

There is an exact version. Start $[l,u]=[0,0]$. For each measured edge error probability a in this stratum, update simultaneously
$$
 [l,u]\longleftarrow
 [\,\operatorname{dist}(a,[l,u]),\ 1-\operatorname{dist}(1-a,[l,u])\,].
$$
If the old parity has probability h of being odd, its disagreement with the next error bit can range from $|h-a|$ to $1-|1-h-a|$, by placing the two events inside or outside one another as far as possible. Optimize over $h\in[l,u]$. Every such coupling can be made conditional on the current parity, preserving the earlier error marginals. Mixtures fill the interval. Thus $[l,u]$ is the sharp range for the final error probability. The range $[v,w]$ for the return probability is $[1-u,1-l]$ if $B=1$, and $[l,u]$ otherwise.

Intersect the return event with the first return. The sharp range of $P(X=Y=1\mid S)$ is
$$
 [\max(0,x+v-1),\ \min(x,w)] .
$$
Combine the endpoints separately with the natural stratum weights. Sharpness here concerns the stated rates. Couple X to the endpoint event by the same extremal placements. Draw the first sign fairly and independently and propagate signs by the chosen products. This also reproduces the complete control pair tables when each single sign is unbiased within its stratum. Any such joint construction can sample X first and then the remaining assignments conditionally. It allows unlimited hidden memory.

For biased signs the full pair distributions can further restrict the interval. A useful feasibility check is that the two measurements of each interior setting have matching marginals. That suffices to extend all the edge distributions to a classical path law by drawing the first sign and then each next sign from its observed conditional law given its predecessor. Zero-probability conditions need no prescription on the observed support. This construction makes **no** assertion about the unmeasured endpoint pair.

## Controlling variation over hidden histories

Here the apparatus has an additional property. An ordinary step always receives a fresh binary input C after the step begins and before the terminal settings are chosen. Both ports may know C. Fix its bias c independently of the scored data. For the second step assume
$$
 P(C=1\mid H)=c,
$$
where H includes the entire hidden history through the midpoint, including X and Z. The input is part of the system being tested on every step. It can affect the dynamics and terminal outputs in any way. If there is no such trusted input, use the preceding result. Introducing an input only on controls would change the tested process. Matching the observed frequency of C does not verify its independence from hidden histories.

In each control aim for edge product $s_i=2C-1$. Since L is odd the endpoint prediction is C. Estimate
$$
 e_+=\sum_{i=1}^L P(Z=1,C=1,D_i=1),\qquad
 e_-=\sum_{i=1}^L P(Z=1,C=0,D_i=1).
$$
Each summand is a joint frequency over the **whole** launch population in its arm. Do not normalize on the flag or on the input. Let $\rho(H)=P(Y=1\mid H)$. Local causality and fresh input imply
$$
 \begin{aligned}
 E[X(c-\rho)_+]&\le c d+e_+,\\
 E[X(\rho-c)_+]&\le(1-c)d+e_-,\\
 E[X|\rho-c|]&\le \max(c,1-c)d+e_++e_- .
 \end{aligned}
$$

**Proof.** On a history with $X=Z=1$, $c-\rho$ is the conditional mass of $C=1,Y=0$ minus that of $C=0,Y=1$. Each positive part is bounded by its corresponding nonnegative mass. Either mismatch requires at least one wrong edge. Average, dropping the condition on X in the error terms, which only increases the bounds. On $X=1,Z=0$ use $0\le\rho\le1$ directly. This also proves the absolute bound with no cancellation between histories.

Consequently
$$
 c(p-d)-e_+\ \le J\le\ cp+(1-c)d+e_- .
$$
One may clip to $[0,p]$. Compare c separately to q and p. For $p>0$, the average absolute deviation of the natural transition from the fresh probability q is at most
$$
 |q-c|+\frac{\max(c,1-c)d+e_++e_-}{p}.
$$
The fraction of arrivals with deviation greater than $\eta>0$ is at most this bound divided by $\eta$. A small subpopulation can still behave arbitrarily. For the one-sided stationarity test, one can use $\kappa=[p^2-c(p-d)+e_+]_+$. No division by p is needed. These comparisons concern a single prepared label and lag. They do not certify every transition of a visible Markov process.

**Imperfect independence.** If $c(H)=P(C=1\mid H)$ can differ from c, add $E[XZ(c-c(H))_+]$ and $E[XZ(c(H)-c)_+]$ respectively to the two directed error bounds. Add $E[XZ|c(H)-c|]$ to the absolute bound. These follow by inserting $c(H)$ between c and the conditional return rate on $X=Z=1$. Under a uniform conditional bias bound $\delta$, each added term is at most $\delta(p-d)$. Use these allowances also when computing a deficit or a confidence limit. A measured average bias alone does not bound these terms.

## A held-out comparison that can fail

Consider fair fresh inputs in both steps. At launch the two designated signs agree. At the first return, let the ordinary process keep its first input as the flag Z. In the stopped arm the signs are individually unbiased and agree exactly for $Z=1$. A fresh launch after one lag repeats that experiment. Thus $p=q=c=1/2$ and $d=0$. On uninterrupted trials C denotes the second input. The following are **specified control data**. The constructions below verify that they are feasible.

Take $m\ge2$, $L=2m+1$. On the branch $Z=C=1$, with probability $1/4$ of reaching it, each port's sign is unbiased and edge i disagrees at rate
$$
 a_i=\frac{m^2}{(m^2+(i-1)^2)(m^2+i^2)}
 \quad(1\le i\le m),\qquad
 a_{m+1}=0,\qquad a_{L+1-i}=a_i .
$$
On every other branch all adjacent signs are opposite and unbiased. Put $A=\sum_i a_i<2/m$. Only $Z=1$ contributes to the error bounds. Thus $e_+=A/4$, $e_-=0$. In particular
$$
 \boxed{(1-A)/4\le J\le1/4,\qquad r\ge (1-A)/4.}
$$
At $m=64$ this gives $0.244979\ldots\le J\le0.25$. The permitted deficit is less than $1/128$ and can be made arbitrarily small by increasing m. This estimate is for exact probabilities. More settings also mean more calibration data in a physical test.

**A classical realization with exact Markov behavior.** Draw the first sign fairly. Outside $Z=C=1$ alternate signs. On that branch let all signs agree except for the following possible changes along the path. With probability $a_i$ for each $1\le i\le m$, change the sign on crossing edge i and change it back on crossing its mirror. These alternatives are mutually exclusive. With the remaining probability use no changes. All control pairs have the specified frequencies. The endpoints agree exactly on $Z=C=1$. This gives the two-step visible rule in which n persists with probability one half and the other label is absorbing. All choices of settings see a single preassigned local table. A second realization changes the sign on just one edge i with probability $a_i$ for each i, using no changes otherwise. It attains the lower endpoint while reproducing the same controls. The interval for J is sharp.

**A competing quantum prediction.** Emit an unbiased pair of equal or opposite classical signs according to Z on the first step. On the second step supply a singlet with a common flag that enables the following axes only for $Z=C=1$. This is a model with memory of the preparation. For all other branches use the same Z-axis spin measurement at both ports at every setting. For the enabled branch define the unit vectors in the Pauli $(\sigma_z,\sigma_x)$ plane by
$$
 u_j=\frac{(m^2-j^2,\,2mj)}{m^2+j^2}\quad(0\le j\le m),\qquad
 u_{L-j}=(-u_{j,1},u_{j,2}).
$$
Measure along $(-1)^j u_j$ at setting j. Both designated axes are always $(1,0)$, including on the branch with varying alternative settings. The singlet gives zero single means and sign correlation minus the dot product of the measured axes. Adjacent disagreement on the enabled branch is $(1-u_{j-1}\cdot u_j)/2=a_j$. At the two designated settings the signs are **always opposite**, so $r=0$. The [checker](ports.py) multiplies the two-outcome projectors against the antisymmetric pair with rational arithmetic and compares every edge table to both classical realizations.

This violation is a chained Bell separation embedded in a temporal test. The final agreement on the scored pair is the disputed observation. Every calibration setting pair, including those using either endpoint separately, has identical statistics in the three constructions. A failure of the joint local test can arise at the terminal comparison alone. It cannot be attributed specifically to hidden temporal memory.

**Why the fresh-input premise matters.** In the first classical model one can draw the second bit at launch, store it unobserved and reveal it on schedule. All recorded statistics, even the score, are unchanged. Conditional on this additional hidden past, the transition on arrivals is then zero or one, always a distance $1/2$ from the fresh rate. Hidden-history control needs a reason to trust the timing and independence of the input. The path inference on ordinary strata does not require this extra premise.

## Precision and failure modes

Fix the lag, sample count N, inclusion rule, settings, tolerated deficit $\kappa_0$ and decision rule in advance. Use a separate calibration of timing and systematic readout errors. Randomly interleave all trial types, including fresh launches. For each indicator of interest, including p, d, q, each edge contribution and the held-out r, let $\pi>0$ be the known probability of selecting its arm, including any preceding choice to continue. For trial j, record the indicator divided by $\pi$ if selected and zero otherwise. Estimate the arm rate by the mean of these N values.

If the choices obey the independence requirements conditional on the earlier trial history, this variable has conditional expectation equal to that trial's corresponding arm probability and lies in $[0,1/\pi]$. For M estimates the simultaneous two-sided radius
$$
 \frac1\pi\sqrt{\frac{\log(2M/\alpha)}{2N}}
$$
around their means covers the respective averages of conditional probabilities with probability at least $1-\alpha$. Subtract the conditional means and apply the conditional bounded-range exponential bound $\exp(\lambda^2/(8\pi^2))$ at each trial. Iteration, optimization and a union bound give the claim. Here $\pi$ is the arm probability. This conservative calculation permits memory of earlier trials, as in the [martingale treatment of randomized Bell tests](https://arxiv.org/abs/quant-ph/0110137). It assumes new choices remain concealed even with that memory. It concerns the sampled population with its actual order. It does not imply stationarity on another run.

Clip to $[0,1]$ after adding systematic allowances. Use a common c across trials. The linear lower bound on J survives averaging over trials. Form $J_L=\max(0,c(p_L-d_U)-e_{+,U})$ using upper error limits and the lower p limit. Require $p_U^2-J_L\le\kappa_0$ before testing $r_U<p_L^2-\kappa_0$. Use no scored outcomes in calculating the tolerance. This bounds a deficit for the pooled population. If stationarity is required separately in different laboratory periods, certify each period separately.

Allowing the stations to learn both setting labels can reproduce all control data while returning opposite signs on the scored pair. Even perfectly unbiased single signs would miss this explanation. Matching rates after fresh preparations also cannot identify the unobserved history of a natural arrival. The proposal thus needs a physically justified separation of port responses in addition to the temporal assumptions discussed by [Zhou and colleagues](https://arxiv.org/abs/1209.2176) and [Vitagliano and Budroni](https://arxiv.org/abs/2212.11616). For an apparatus without this separation, the [earlier criterion](criterion.md) describes the need for an independent constraint on the untouched continuation.

Run **python3 -IBS ports.py**. The program uses only the standard library. It checks the finite assignments, the parity interval calculation and the example, without simulating a laboratory or validating its isolation.
