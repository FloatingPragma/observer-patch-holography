# A source changes the sender's echo time while the charge returns on time

**2a · What the sender learns.** On two shortest paths of the [15-station survey](../../cycle/README.md), changing an interior colour correlation changes the work of the next exchange. Two return measurements at the sender determine this work and predict two independent readings at the other end. In a restricted preparation one measured source term alone suffices.

**2b · What this means for ranging.** For both paths a particular source mixture moves the first detectable **sender-only** change from four to five sender visits. The reverse reading remains four. The first **joint** return in both directions remains four, with probability 0.003847038. A coherent alternative cancels the sender-only change. This is a measurable change in an apparent range. It does not establish slower propagation or gravitational redshift.

[Comparison table, counts and provenance](receipt.json) · [Native release and interval replay](shift.py) · [Controls](test_shift.py) · [Finite identities](Shift.lean)

## Sites, clocks and preparation

The v5 job `20261216-v5-r13952-02`, Level 202, seed 2026120202, shot 0 has manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1,597,150,000 to short station names. The [survey](../../../../openwave/echo/survey.json) has exactly two shortest paths between A₂ and 787.

| Sender | X | Y | Z | Mirror |
|---:|---:|---:|---:|---:|
| 1113 | 790 | 796 | 785 | 787 |
| 1113 | 1118 (observer 0) | 1106 | 785 | 787 |

These are fresh simulated follow-ups, each on an isolated path. The third route has eight links. The two shorter paths use the same measured priorities up to disjoint ordering. From left to right number the four edges 0 to 3. Release 0 and 2, then 1 and 3, and repeat. Both end clocks count active visits to their own edge. Start the delay at completion of the first such visit. The two sensor comparisons use **the same local clock and exposure**. No calibration of a visit as physical proper time enters.

Use the [survey pilot](../../../../openwave/echo/pilot.py) charge contrast and blank links. Before an independent uniform permutation of the three positive colours 1, 2, 3, the five labels are
$$
 (5,X,2,1,1),\qquad \Pr(X=1,2,3)=(1-u-p,u,p).
$$
Thus X matches Z, matches Y, or matches neither. Read these alternatives by comparing the sharp reports of X, Y and Z on source copies. Keep their frequencies hidden from the sender's inverse. On reverse copies put 5 at the other end and 1 at the original sender, keeping the interior colours in place. All loads are single so the [recorded primary](../../../../SPEC.md#primary) holds every input.

Charges, fields, one-site distributions and contact order are fixed within each direction. For $u=0$ even every adjacent **forward** opening distribution is fixed when $p$ changes. There are still changing correlations across nonadjacent sites, including with the far end that duplicates Z's initial colour. The trial varies prepared correlations. It is not a local intervention on otherwise independent matter. At the reference preparation of the original survey all untagged colours were identical. That restriction is relaxed here.

## The source and the calibrated first variation

Let $h$ be the first transfer probability of the charge tag. Write $g=\pi/4$, $b=\sqrt{g^2+(8/108)^2}$. The two-state transfer gives $h=(g\sin b/b)^2=0.4990462653$. Put $c=(1-h)/2$. X and Y compare colours just after their first separate contacts on fresh copies. X still holds its original colour with probability $1-h$, otherwise it holds 5. Y holds either of the two distinct colours of Y and Z with equal probability. Their equality frequency is therefore
$$
 r=c(1-p).
$$
Both reduced inputs are diagonal on each sharp launch because the partners record orthogonal alternatives. Averaging over preparations keeps them diagonal. The swap expectation just before the first X–Y activation equals $r$. With the [registered exchange energy](../../../../../reciprocal_seam_v4/dynamics.py#L156), the expectation difference between the ordinary second layer and parking X–Y while retaining Z–787 and the electric term is
$$
 W=\frac{3\pi}{2}(1-r),\qquad W'(p)=\frac{3\pi c}{2}=1.18034443 .
$$
The replay checks the full activation and the parked control. The sender's first stay calibrates $2c$ independently. The source-only inverse is $p=1-2r/(1-h)$. The other active edge, the electric expectation in that layer and the first layer's total expectation are common to the three branches. These conclusions concern the forward preparation. The reverse source comparison occurs in a different order.

The registered sharp opening reports on the three interior homes have entropy
$$
 S=\ln6+H(1-u-p,u,p).
$$
There are six distinct permutations for each alternative, since Y and Z differ. On $u=0$ the reference $p=1/3$ gives $dS=(\ln2)\,dp$. A full-support reference permits an independent test of the other perturbation. Choose the weights $(2,2,1)/5$, equivalent to counting the two possible matches equally and giving the third alternative half the weight of each match. For every mixture
$$
 S-(\ln2)p=\ln15-D\big((1-u-p,u,p)\Vert(2,2,1)/5\big).
$$
Consequently $dS=0.58724146\,dW$ at that reference for **both** directions. This gain follows from the chosen reference and the measured exchange term. In general it is $\partial_p S=\ln((1-u-p)/p)$ at fixed $u$. The choice of reference is supplied. The entropy of the jointly read colour triples is an operational regional candidate. The work is a generator expectation on that same experiment.

## Predicting the remote reading

On separate copies, let the mirror ask at first charge arrival whether it holds label 5. Withhold the answer. Compare the sender's charge frequency against the run omitting the question. This gives $\Delta_j$, marked minus ordinary, at local delay $j$. The **joint** reading counts a yes at the mirror and a later tag at the sender. Continue at the next actual layer after the question.

| X before relabeling | Forward $\Delta_4$ | Forward $\Delta_5$ | Reverse $\Delta_4$ | Reverse $\Delta_5$ |
|---|---:|---:|---:|---:|
| 1 | −0.00335203 | 0.05569133 | 0.03412065 | 0.08578065 |
| 2 | 0.01104825 | 0.10710706 | 0.01170787 | 0.05662443 |
| 3 | 0.01206713 | 0.05828889 | 0.01856829 | 0.03473441 |

For each column $D$ write $D_i$ for its three calibrated values. Every trial predicts
$$
 D=D_1+(D_2-D_1)u+(D_3-D_1)p.
$$
On $u=0$ the forward first contrast has slope **0.01306327 per unit work**. On the full triangle keep $p$ fixed and change $u$. This changes both early echoes at fixed work. At the full-support reference the entropy derivative vanishes in this direction too. Thus a single gain from total work cannot describe this detector.

Conversely the two forward contrasts recover both coordinates. The two-by-two determinant is $-0.00075538160$. Each contrast alone loses a direction of nonzero work. The four test mixtures recover $u,p$ within 0.000191 and 0.000698 and predict all eight reverse readings within propagated bounds. The [receipt](receipt.json) includes counts for the reference, matched work, higher work and another mixture. The decoder uses two independent terminal stops. It receives neither of the source reports.

## Separating access, clock and interference

At first passage each outward or returning step must transfer the unique tag at its earliest opportunity. The field on each crossed edge has magnitude four and the other links are blank. Each such transfer has probability $h$ in either direction. Exchanges of equal-charge spectators act unitarily on the unresolved colours. The unique shortest tag history therefore has squared norm $h^8$ for the joint return irrespective of $X$. No joint signal is possible before delay four. This extends the [uniform-background comparison](../echo/PLAN.md) to the indicated varying colour words.

At the sender's terminal detector split the unobserved alternatives into amplitudes $a,b$ for yes and no at the mirror. The joint signal is $\|a\|^2$, while $\Delta=-2\operatorname{Re}\langle a,b\rangle$. On $u=0$ the first contrast has a unique zero at
$$
 p_*=-D_1/(D_3-D_1)=0.21739381421605018\ldots .
$$
This is an intentionally tuned cancellation control. At $p_*$ the forward fifth contrast is 0.05625602 and the reverse fourth is 0.03073967. At the fixed rational setting $217393814/10^9$ the forward fourth contrast has magnitude below $4\times10^{-12}$, inside the survey's $10^{-10}$ numerical threshold. The interferometric control gives $-2\operatorname{Im}\langle a,b\rangle=-0.00609118$ at that stop. It could be read by taking half the difference of the terminal probabilities for phases $-i$ and $+i$ on the yes component. This last phase test is a calculated **extra** instrument. The signed zero, the fifth contrast and the positive fourth joint reading require no added phase operation.

The first detected change thus gives five visits forward and four in reverse on both shortest paths. The joint test gives four both ways, on the same clocks. Positive constant clock conversions cannot make both pairs reciprocal, since $4a=4b$ and $5a=4b$ conflict. The cancellation is isolated in the ideal probability model. With finite sensitivity a band of mixtures suppresses the echo. There is no smooth range derivative on either side of this isolated zero from the first-change rule. The calibrated charge pilot remains consistent with the original survey for joint access on these routes.

## Verification and remaining premise

The first calculation runs [v5](../../../../dynamics.py), carrying forward the layer phase. The independent 160-bit calculation uses the electric phase $16i/108$ for a tag at path position $i$ measured from the sender. On a tag contact remove the mean diagonal phase. The two resulting eigenvalues are $\pm b$. Other active pairs have the neutral swap amplitudes $(1-i)/2,(1+i)/2$ with $i$ here the imaginary unit. The resulting analytical transfer agrees with the numerical sector exponential within $2\times10^{-12}$. We selected the cancellation after exploring path orders and colour words.

On fresh simulated cohorts use $2^{40}$ copies per proportion. The [sample tables](receipt.json) order the counts as joint, ordinary, unread mark for delays 4 and 5. The inverse tables give ordinary and marked counts separately. Over 144 proportions the simultaneous error radius $4\times10^{-6}$ has Hoeffding risk below $2\times10^{-13}$. The finite detection cutoff $2\times10^{-5}$ gives the same delay choice. Neither this cutoff nor the finer numerical one certifies a physical clock duration.

For the [Einstein small-ball implication](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5335), stationarity on a proper volume matched through this family and identification of the three-home entropy would require $\eta\,\delta A|_V=-(\ln2)\delta p$ at the full reference. A differentiable function only of the first joint probabilities or delays has zero derivative here. Either individual forward contrast varies also with $u$ at fixed $p$. The two together recover the required source, so defining an area from their inverse would reuse the source calibration. An independent tangential length or an implication fixing it on these same preparations remains necessary. There is no demonstrated identification of the activation expectation with conserved stress or of the exchange clock with proper time.

## Replay from RER

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.common.gravity
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/common/gravity
python -B -W error -m "$pkg.shift"
python -B -W error -m pytest -q -p no:cacheprovider "$folder"
(cd Lean && lake env lean -DwarningAsError=true "../$folder/Shift.lean")
```
