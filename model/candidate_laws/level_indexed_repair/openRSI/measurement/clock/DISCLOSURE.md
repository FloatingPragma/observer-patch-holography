# What can one private receipt predict about the other question?

**2a and 2b · Level-indexed repair v0.1.** Two candidate reports look equally random with the first two receipts of the junction. With its third Z receipt, one report predicts the M answer on the matched release perfectly. The other succeeds only half the time on a specified balanced preparation. Every improvement over half has an exact price in distinguishability of two mixtures. Even after accounting for that difference, **a second pair of mixtures remains indistinguishable** and rules out the original positive matrix calibration for any such improvement.

This comparison uses one direct Z record and a private report. The [two-copy comparison](JOINT.md) instead uses two separately enrolled sources. Here the direct M release is used to score the forecast. No reader obtained two detector outcomes from a single release.

## The observations

Use the [three facing pairs](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/README.md) with the [late detector choice](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/after/README.md). Read masks 3 or 5 as plus and 7 as minus. The junction J records two signs $a,b$ and an issue before the final question. For Z the controller funds third U with two units. For M it funds third V instead. In the direct preparation each of U and V has already received one sign, denoted by $u,v$ respectively, on its own first receipt.

| Placement | J | Third U | Third V |
|---|---:|---:|---:|
| Complete Level 4 | 1028 | 1074 | 77 |
| Level 202 collars of widths 5 and 6, opposite traversal senses | 32674306 | 32676968 | 32676905 |

Match the same placement, writer instruction and gate order in the [late books](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/after/books.json.gz) and [original records](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/books.json.gz). The [replay](disclosure.py) verifies all 128 instructions per placement, including the unenrolled controls. J receives $(a,b,u)$ on direct Z and $(a,b,v)$ on direct M. On direct Z, V has exactly two incoming signs in order $v,u$. Its entire payment word is determined by that pair at fixed placement. Even the [private exchange](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/after/acquire.py) before the detector choice gives V this same word, as do the blank and the mark at their respective stops.

Take $y=(a,b,u)$, $z=abu$ and $D=1$ when $u\ne v$, zero otherwise. The matched direct M answer is $m=abv=(-1)^D z$. This is a prediction about a separate setting. For example, after the blank or mark the actual later V outlet always receives 7, so its comparison with J gives $-ab$ regardless of $v$.

Use equal mixtures of the two poles on each [enrollment](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py). These are balanced **within each axis**. The [late experiment's](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/after/README.md#which-phase-comparison-survives) separate two L+ to one Z+ census is outside this table. Each column gives the number of splits on V's two receipts.

| Gate order | Z | L | R | M | N | T |
|---|---:|---:|---:|---:|---:|---:|
| Straight | 48/64 | 40/64 | 40/64 | 48/64 | 32/64 | 72/128 |
| Turned | 48/64 | 48/64 | 32/64 | 40/64 | 40/64 | 80/128 |

In each column $y$ is uniform on the eight triples **conditional on either value of D**. In particular $(a,b,u)$ and $(a,b,v)$ have identical laws. The first two signs with either candidate report give no test of which axis was enrolled. Keeping the Z triple and V's first sign together makes the disagreement observable. J already holds U's first sign in the Z triple, providing the control.

## A sharp relation for every finite disclosure

Work first in straight order. The reported data are $(y,r)$ where $r$ is any finite message sampled by a fixed channel from V's direct Z word and optionally $y$. Include any refusal as a message. Give the channel no ticket label, other private book, enrollment or information from the matched M release. The reports are a calculation pooling the archived records. A physical communication channel to J and any randomization are supplied.

Write $P_A$ for the resulting distribution on the balanced pool of axis $A$. Let $H_i$ be the law given $D=i$. It is the same across pools since $y$ is uniform given $D$ and V's word is fixed by $y,D$. With total variation $\mathrm{TV}(p,q)=\frac12\sum|p-q|$,

$$
 P_Z=P_M=(H_0+3H_1)/4,\qquad P_N=(H_0+H_1)/2,\qquad
 \Delta=\mathrm{TV}(P_Z,P_N)=\tfrac14\mathrm{TV}(H_0,H_1).
$$

On the N pool, guessing the matched M answer given $(y,r)$ is equivalent to guessing D, which has equal priors. Choosing the more frequent value in each cell gives

$$
 S_{\rm best}=\tfrac12\sum_{y,r}\max(H_0(y,r),H_1(y,r))
             =\tfrac12+2\Delta,\qquad 0\le\Delta\le\tfrac14.
$$

The U report gives $\Delta=0$. The V report gives $\Delta=1/4$ and $S_{\rm best}=1$. Disclosing V's sign with independent probability $t$ and otherwise reporting a refusal attains every intermediate point, with $\Delta=t/4$. In turned order the original L and R inputs give the M and N poles respectively. Using these names for the **output** axes gives the same test with unchanged decoding.

## The surviving equality tests the calibration

Take the public questions to be the direct signed products Z, M, N (settings 0, 4, 7) and the refined Z record $(y,r)$ with its product. Each choice uses a fresh preparation. Allow the six signed poles and their mixtures. The [ordinary trine calibration](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/PROOF.md#the-two-trines) assumes finite positive density matrices and effects, affine mixing, trace probabilities and equal densities for preparations with identical distributions on all these questions. It extends to this interface **if and only if $\Delta=0$**.

For necessity keep only the four Z and M poles. On the original N question as well as the other two products, each antipodal pool gives fair answers. Their refined distributions still coincide by $P_Z=P_M$. Thus they must have one density $\Omega$. The argument makes **no identification with the N pool**. Compress to the support of $\Omega$ and use Z, M, N for the three signed contractions. Certainty on each pair of opposite Z or M poles gives

$$
 Z^2=M^2=I,\quad [\Omega,Z]=[\Omega,M]=0,\quad
 \rho_{A,s}=\Omega(I+sA)\quad(A=Z,M).
$$

Indeed the two pole supports lie in opposite extremal eigenspaces and span that support. The measured cross means on the positive poles are $-1/2$ for every other question. Consequently $\operatorname{tr}\Omega(Z+M)^2=1$ and $\operatorname{Re}\operatorname{tr}\Omega N(Z+M)=-1$. Since $N^2\le I$, the weighted square of $N+Z+M$ has trace at most zero. Positivity and faithfulness force $N=-Z-M$ and $N^2=I$, hence $ZM+MZ=-I$.

For any fine effect $E_{y,r}$, its Z product $z$ is certain on that cell. The effects sum by sign to $P_z=(I+zZ)/2$, so $E_{y,r}=P_z E_{y,r} P_z$. The anticommutator gives $P_z M P_z=-zP_z/2$. This predicts on an M pole of sign $s$

$$
 p_{\rm fit}(y,r\mid M_s)=(1-sz/2)\,P_Z(y,r).
$$

The archived M poles give $H_0(y,r)/2$ where $z=s$ and $3H_1(y,r)/2$ where $z=-s$. Indeed the matched M setting reads $s$ with certainty on this pole, so conditioning the balanced pool on $m=s$ selects exactly that half. Subtracting the prediction gives $\pm3(H_0-H_1)/8$ cell by cell. For **either pole** the total variation error is $3\Delta/2$. With V's first sign it is $3/8$. This is the discrepancy with the other calibrations held exact, without a refit.

Conversely, $\Delta=0$ gives $H_0=H_1$. Every triple has positive probability under both, so for each $y$ the report channel gives the same distribution for either value of D. It is ordinary processing of $y$ throughout this menu. The trine qubit realization measures the selected signed axis and samples a uniform triple of the required product on Z. The replay checks this conditional uniformity on both poles of every trine axis. Processing that triple reproduces the report. The indicated axes span the preparation plane, so equality of the product statistics already identifies equal densities there.

The exclusion concerns this calibrated report, its specified comparisons and the common-density premise. Private instructions with a classical table still reproduce all the records. The census weights and gate orders were supplied. No elapsed time, Born sampler or intrinsic quantum incompatibility follows. A larger set of comparisons distinguishing the Z and M pools could remove the premise.

[Refitting the whole measurement](REFIT.md) gives a sharp error bound when all the other probabilities can change too.

## Replay

Run `python3 -IBS disclosure.py` here. The script verifies digests, matches the five local books in each pair of direct trials, and reads J's three signs at all 3,072 original settings. It checks both gate orders, the three cross means, all 16 deterministic binary disclosures of V's four words, nine erasure probabilities and a three-outcome channel depending on both readers. The argument above covers arbitrary finite channels. The counts are exact on the archives and repeated tickets carry no extra sampling precision.
