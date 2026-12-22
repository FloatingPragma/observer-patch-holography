# Experiments for the Mamenas-Visser law

On the 12-port cell, a measured contrast predicts a signed change in a local detector's click rate. The proposed seam gives a CPTP channel for each fixed contrast. Recomputing the contrast from the input pair breaks the mixture identity required of a single quantum channel. On two registers served by the same channel, the law removes coherence between sectors and leaves every mismatch confined to the sectors at its original size. [Replay](__main__.py) · [Complete records](results.json)

## Declared construction

The replay uses the registered 12 ports, 30 seams and 20 faces. It sets $v_p$ to the unnormalized icosahedral coordinates in the carrier's labelling, takes $\hat v x=v\times x$, and applies $\sigma(\varphi)=1-\varphi$ to the golden coordinate. The observer experiments set $Q_p=0$. The channel audit also uses a seeded set of nonzero Hermitian $Q_p$ and an independent rank-2/rank-4 partition. The experiments use the two rank-three blocks as their sector projectors, the Hilbert–Schmidt contrast $s=\sqrt{\Phi}$, and the proposed $\theta=\pi/5$. The tests declare when they use a single probe, apply the same local operation at both ends, or route a probe around a face. All calibrations, preparations and detectors are supplied on the executable model. [Carrier](../../executable_model/carrier.py) · [Registered seam and observation domain](../../candidate_laws/mamenas_visser/README.md)

## Fixed contrast and mixture consistency

Write $\mathcal P(X)=\sum_k P_kXP_k$. Since $D_p^\dagger=-D_p$, both $i\Gamma$ and $\Delta=i[D_a,D_b]/2$ are Hermitian. Thus $W_s=\exp(i\theta[i s\Gamma+s^2\Delta])$ is unitary for real $s$. For fixed $s$ and a projective partition,

$$
\mathcal T_s(X)=W_s\mathcal P(X)W_s^\dagger,\qquad
\sum_k (W_sP_k)^\dagger(W_sP_k)=I.
$$

The same Kraus sum with $I\otimes W_sP_k$ preserves positivity in the presence of any reference. The 600 numerical cases had maximum entrywise Kraus completeness error $6.7\times10^{-16}$. The smallest Choi eigenvalue was $-1.9\times10^{-15}$, within numerical roundoff. [Channel audit](results.json) · [Kraus criterion in Lean](../../../Lean/Dynamics/ChoiCPTP.lean)

The same one-copy density can arrive as a directly prepared mixture or as pooled runs whose preparation labels are hidden. Fix the second endpoint at $\tau=P_2/3$ and vary the first as $\rho_t=(1-t)\tau+t\pi$. Here $\pi$ projects onto the cross-product axis of seam $(0,1)$ in the second triplet. The detector reads $\pi$ on the first register after the seam. Recomputing $s=t\sqrt{2/3}$ for $t=1/2$ gives click probability **0.663532**. Pooling the $t=0$ and $t=1$ detector records gives **0.654210**. The simulated count difference has a 95% interval of **[0.00657, 0.01401]**. With one frozen $s$, both ways of preparing the mixture give the same probability. [Mixture records](results.json) · [Regression tests](test_n4_register.py)

The failure is exact. For $u=\sigma(v_a)$ and $v=\sigma(v_b)$ the rotation vector in the second triplet is $-\theta[s(u+v)/4+s^2(u\times v)/8]$. The two axes are perpendicular. With $A=\theta\sqrt{2/3}\Vert u+v\Vert/4>0$, the return probability to $\pi$ is $p(t)=1/3+2t/3-A^2t^3+O(t^5)$. A fixed channel on the input pair would make the output click probability affine in $t$, since $\rho_t\otimes\tau$ is affine, including for an apparatus with a fixed auxiliary register. This witness in the second triplet is independent of the choice of $Q_p$. A separately supplied or measured classical contrast selects a member of the CPTP family.

## From SWAP readings to a detector prediction

Observers use independent pairs of copies for three SWAP measurements and compare the sign means $\mu_{aa},\mu_{bb},\mu_{ab}$, with $\mu_{ab}=\mathrm{Tr}(\rho_a\rho_b)$. The identity $\Phi=\mu_{aa}+\mu_{bb}-2\mu_{ab}$ is the source measurement. A shared frame and reproducible independent preparations fix the meaning of the three comparisons. The endpoint stock in the held test is a pure launch along $v_a+v_b$ and a uniform first-triplet reference. The detector projects onto the equal superposition of two unit vectors along $v_a+v_b$ and $(v_a\times v_b)\times(v_a+v_b)$. [SWAP measurement of overlap and purity](https://arxiv.org/abs/quant-ph/0203016) · [Hilbert–Schmidt distance protocol](https://arxiv.org/abs/quant-ph/0108119)

On seam $(0,1)$, 200,000 simulated trials per SWAP cohort give $\widehat\Phi=0.65641$ and a 97.5% interval $[0.64020,0.67262]$. For $N$ shots per cohort the Hoeffding radius is $\sqrt{12\log(2/\alpha)/N}$, from the ranges of the independent signs with weights $1,1,-2$. The finite implication from $s=\sqrt{\Phi}$ to the detector probability propagates this interval using

$$
|p(\hat s)-p(s)|\le \Vert W_{\hat s}-W_s\Vert_{\mathrm{op}}
\le \theta\bigl(\Vert\Gamma\Vert_{\mathrm{op}}|\hat s-s|
                    +\Vert\Delta\Vert_{\mathrm{op}}|\hat s^2-s^2|\bigr).
$$

The first inequality uses the trace distance of the two normalized outputs on the same pinched input. The second follows by integrating the difference of the two unitary exponentials. The source records imply a click probability of **0.34024 ± 0.00924** on this construction. The independent held simulation gives **67,509 / 200,000 = 0.337545** with a 97.5% sampling radius of 0.00331. The two allowances cover the comparison jointly at a confidence level of at least 95%. The held detector's Born probability is 0.33789, with 0.50000 when the commutator is removed at the same contrast. [Source and held counts](results.json) · [Premise closure](../../../AGENTS.md#closing-a-physical-premise)

The proposed Hilbert–Schmidt contrast is even under endpoint interchange. Interchanging the endpoints leaves $\Gamma$ fixed and flips $\Delta$. The same detector then has probability **0.66091**. Carrying the ordered seam and the reader together preserves its probability across all 1,800 seam/rotation tests to $9\times10^{-16}$. Sorting the moved endpoints by port label reverses their order in 900 cases and changes the click probability by up to **0.32302**. On a second launch aligned with the cross-product axis, forward then reversed service returns with probability **0.45638**. Forward then its adjoint returns with probability 1. The supplied three-step probe routes on all 20 faces resolve the commutator relative to the control with that term removed. For $0\to5\to1\to0$ the probabilities are 0.15292 with the term and 0.18111 with it removed. [Rotation, echo and face records](results.json)

## Which disagreement does the seam repair?

For the common-channel update of both endpoints, put $d=\rho_a-\rho_b$. The orthogonal Hilbert–Schmidt decomposition into within-sector and between-sector terms gives the exact identity

$$
\Phi_{\mathrm{after}}=\Vert W_s\mathcal P(d)W_s^\dagger\Vert_{\mathrm{HS}}^2
=\Vert\mathcal P(d)\Vert_{\mathrm{HS}}^2
=\Phi_{\mathrm{before}}-\sum_{k\ne j}\Vert P_k d P_j\Vert_{\mathrm{HS}}^2.
$$

The exponent therefore changes the resolved turn, while any decrease of $\Phi$ in this update comes from pinching. In the two-triplet partition $W_s$ preserves each triplet for every $Q_p$. Two observers starting with uniform preparations in opposite triplets continue to read opposite sectors on every trial, with exact $\Phi=2/3$ both before and after. Two orthogonal preparations within the first triplet keep $\Phi=2$. Starting one port with the first uniform triplet and the other eleven with the second keeps the mean seam mismatch at $1/9$ through eight full sweeps in carrier order. [SWAP readings and paired records](results.json)

Appending a common probabilistic swap to $\mathcal T_s\otimes\mathcal T_s$ is a separate control. Its marginal difference is $(1-2\lambda)\mathcal T_s(d)$ for any joint input, since the swap interchanges the marginals. Hence at swap probability $\lambda=1/4$ the opposite-triplet mismatch drops from $2/3$ to $1/6$. The first-sector frequencies move from $(1,0)$ to $(3/4,1/4)$. On each trial the two sector records are opposite. [Joint channel and swap](../../candidate_laws/mamenas_visser/candidate.py) · [Paired sector counts](results.json)

## Committed records

At $s=0$, $W_s=I$ and the pinching remains. For identical coherent inputs, a supplied phase-sensitive detector across the two triplets changes from unit return probability to $1/2$. That prediction uses an apparatus that can compare the relative phase across the sectors.

For a separate sharp read $P_E$ on the output, the record occurs with probability $\mathrm{Tr}(P_E\mathcal T_s(\rho))$, followed by the proposed Lüders conditioning on that output. A zero-probability record has no conditional branch. If the observer commits the Kraus label $k$ itself, its probability is $\mathrm{Tr}(P_k\rho)$ and the branch delivered to the next reader is $W_sP_k\rho P_kW_s^\dagger/\mathrm{Tr}(P_k\rho)$. It repeats with certainty in the transported projector $W_sP_kW_s^\dagger$, which equals $P_k$ for the two triplets. Two successive sector readers agreed on all 200,000 simulated trials on the enrolled probe. The separate paired records above test whether the repair brings the two endpoints into agreement. [Public record counts](results.json) · [Instrument checks](test_n4_register.py)

## Interval Echo clock comparison

The Interval Echo traveller and home observer publish each accepted tick as a local bit, including zeros for quiet or suppressed service. Their native hands accumulate these bits and their reunion readers compare the elapsed words. In the combined protocol each accepted bit triggers one N₄ seam step at a supplied fixed contrast $\Phi=2/3$. Zero holds the hand. A separate analyser reads two phase quadratures within the first triplet. The preparation is a superposition of its central and upper generator levels. The listeners, contrast, trigger and analyser are supplied. [Interval Echo tick publication](../interval_echo_clock/PUBLICATION.md) · [Combined replay](clock_bridge.py)

Let $H_s=i s\Gamma+s^2\Delta$. On either declared triplet, the registered step is conjugation by $\exp(i\theta H_s)$, since the sector projector fixes the input to that block. Hence $n$ accepted steps agree exactly with the continuous rotation at exposure $n\theta$. With the supplied preparation, the N₄ phase advances by 0.44829643 radians per accepted tick. The native Interval Echo dimer has phase step $\pi/16$ at the same tick. In two material journeys on 20 cells the traveller's reunion words were 11 and 15. Counting all positive primaries gives 12 and 16. The N₄ in-phase reader gave **60.72%** and **95.22%** on the accepted streams, with predictions 60.86% and 95.21%. The all-primary control gave **81.06%** and **81.30%**. Each setting had 80,000 simulated trials. [Native dimer](../interval_echo_clock/modular_reference/README.md) · [Tick words and both quadratures](clock_records.json)

The two triplets give 18 complex matrix dimensions of within-sector evolution. On the full 36-dimensional matrix space the seam map has rank 18 because it deletes the cross-sector blocks. Any finite-dimensional continuous semigroup starting at identity is invertible as a linear map at every finite time. For an exposure $t$, split it into enough small equal pieces that each piece is close to identity and invertible. The product is then invertible. Thus the full N₄ step has no such continuous embedding on that register.

Even within one triplet, the integer tick records admit distinct interpolations. Shifting the upper generator level by $2\pi/\theta$ gives the same sampled unitary. The two half-tick return probabilities are **98.749%** for the declared generator and **1.251%** for the shifted one. A fractional exposure distinguishes them. The combined records establish a phase hand driven by the supplied Interval Echo tick signal. A native coupling and an independent time calibration are additional premises for an autonomous observer clock. [Half-tick control](clock_records.json)

Synchronizing a protected scalar word to the same accepted bits removes the waiting-time spread at a given public count. The phase hand reads that count independently, and a matched population reference reproduces its phase by modular flow. [Field refinement and modular calibration](CLOCK_FIELD.md)

## Replay

```sh
python -B -O -m model run --law mamenas_visser --output /tmp/n4-results.json
python -B -O -m model.experiments.mamenas_visser.clock_bridge --output /tmp/n4-clock.json
python -m pytest -q -W error model/experiments/mamenas_visser
```

The scorecard records the discrete cell channel, the local sector instrument and the repair counterexample. [Candidate evaluation](../../candidate_laws/mamenas_visser/EVALUATION.json)
