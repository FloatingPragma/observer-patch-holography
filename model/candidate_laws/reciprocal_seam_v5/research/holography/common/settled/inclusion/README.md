# One public journal for overlapping spherical cuts

[Plan](PLAN.md) · [Experiment](journal.py) · [Receipt](journal.json) · [Tests](test_journal.py) · [Lean](Journal.lean)

**2a · Result.** H records one of D, B, blank at its first disclosure slot, or waits. A repeated neutral transmission on a calibration path and one fair setting per offered report suffice for the entire sequence. Every smaller cut is a literal prefix. The entropy slope for moving action between two programs is **0.12541 ± 0.01152** nats at $R=3/4$ and **0.07802 ± 0.01259** at $7/8$. Both readings use the same journal and every offer.

A distinct obstruction holds for the [three-answer replacement reports](../scatter/SPLIT.md). They give the same entropy derivatives separately, yet no random decoder of the largest three-answer report alone can recover all the smaller reports. The observer must keep more information. The slot of first disclosure suffices.

**2b · Scope.** This realizes the entire concentric entropy kernel in a single classically recorded algebra for any finite survey. The geometry side still requires an independent identification with the **same physical regions**, a calibrated action and a fixed-volume area response. The construction supplies a test of that premise. There is no geometry output in the controller.

## What H receives

The [moving-centre experiment](OFFCENTRE.md) compares two localized preparations. The [common receiver journal](../raytensor/SCREEN.md) instead uses one stationary supply of hidden pilots, with the same mark on every overlapping disclosure. Its [physical test](../raytensor/COMPLETION.md) distinguishes action and area conventions.

Use [v5 Level 202 fork 204](../scatter/REDISTRIBUTION.md), job `20261216-v5-r13952-02`, shot 0. [Manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. [Opening](../returns/sites.json) SHA-256 `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. Add 1600534000 to D,B,A,C,X,Z,U,T,H,Y = 782,777,730,731,728,776,729,550,556,559.

The [source receipt](../scatter/redistribution.json) supplies the *offered* reports before retention, clock comparisons, and independent terminal signs and odd counts. The code verifies both 54-visit programs on all three label preparations and pins the receipt. It reuses those simulated counts exactly, adding a simulated disclosure protocol. No hidden chronology is inferred from aggregate counts. The archive supplies the opening. Each transfer direction has $N=2^{27}$ offers per program with $p_0=1/2+t,\ p_1=1/2-t$, $t=\pm1/16$, and label probabilities $P(p)=(p/2,p/2,1-p)$.

1. **A pilot on separate copies.** Launch a sharp A or C and apply a CX turn, asking X for occupancy after each turn. Stop at the first hit. The [registered generator](../scatter/phase.py) includes the common electric phase $2/108$. A survives with probability one. C survives $j$ checks with probability $s=2^{-j}$. A single list of first hits calibrates every cut. To sample two intervening apertures, order each pilot by one independent uniform rank among 105, drawn with seven fair HY bits and retries before clearing H. When fraction $v$ have had their next visit the survival probability is $s=2^{-j}(1-v/2)$. Fractions $6/7$ after two checks and $14/15$ after three checks give $s=1/7,1/15$. These two additional stops were added to compare directly with the [fixed-volume predictions](../scatter/CUTS.md). All other stops use complete checks.
2. **One comparison rule.** For each original offer park the sharply read neutral at D. Make 24 fair DB comparisons with restoration on displacement to obtain one midpoint $U=(j+1/2)/2^{24}$ in $[0,1]$. Let $h_i=\nu_0/\nu_i$ be the central-to-cell rate ratio, computed from the three [written clock tapes](../scatter/REDISTRIBUTION.md#records-and-comparison). At each stop compare $h_i$ with the measured survival of the mixture $((1-U)/2,(1+U)/2)$ of the two sharp pilots, divided by the geometric mean of the two pole survivals. Send the offered report on the **first** positive stop satisfying
$$
 H_s(U)=\frac{(1-U)+(1+U)s}{2\sqrt{s}}\ \ge h_i .
$$
   The implementation compares squared integer counts. No fresh ticket, aperture-specific area, entropy or theoretical radius enters this comparison. The gain convention, clock comparator and controller are supplied apparatus.
3. **Physical readout of the prescribed bits.** On the [additional HY preparation](../scatter/load.py), after the eight-home read, H takes its neutral from Y and parks it at T. The controller uses T for a one and U for a zero. Two full TH transfers let H check its stock and check reset. Restore T from U after a zero. TH and UT carry fields $-2,-1$. The code checks these operations and all 25 possible histories. Each slot carries two bits for waiting or the three distinct answers. Later slots are silent zero words. H only sees its local stock checks. A separate controller has the route, label and setting and directs the transmissions. That classical control, isolation and restriction of side information are assumptions. Slot order is local record order, with no conversion into proper duration.

## Why the same stream works

Let $R=(1-s)/(1+s)$, $\gamma=(1+s)/(2\sqrt s)$ and $w=(1-s)/(2\sqrt s)$. The crossing is $\gamma-wU\ge h_i$. Its threshold $(1+s-2\sqrt s\,h_i)/(1-s)$ increases as $s$ decreases for $h_i\ge1$. [Lean](Journal.lean) proves the rearrangement and order. Clipping below zero and using a continuous uniform setting gives
$$
 b_i(R)=\Pr(\text{visible by }R)=\frac{(\gamma-h_i)_+}{w}.
$$
The calibrated angular dictionary is $h_i=(1-r_i^2)^{-1/2}$. Thus $b_i=[1-\sqrt{1-R^2}/\sqrt{1-r_i^2}]_+/R$. Any finite list can share one pilot order, with rational ranks or approximations to the required subdivisions. The finite ticket error is at most $2^{-25}$ per cut. The actual pilot and bounded ticket have finitely many outcomes.

For cell frequencies $\lambda_i$ define $a_{ji}=\lambda_i(b_i(R_j)-b_i(R_{j-1}))$, initially $b_i=0$. Slot $j$ has fixed mass $m_j=\sum_i a_{ji}$. Its conditional occupancy is $x_j=\sum_i a_{ji}p_i/m_j$. Omit zero-mass slots. The prefix distribution has one waiting outcome of mass $1-\sum_{j\le k}m_j$ and answers $(j,X)$ of probability $m_jP(x_j)_X$ for $j\le k$. Hence the OPH central Shannon entropy is
$$
 S_k=H(\text{waiting or first slot})+\sum_{j\le k}m_j H(P(x_j)).
$$
The first term is fixed under changes of $p_i$ at fixed frequencies and calibration. In particular the slot clock is not recalibrated with the source. The reference modular prices within each disclosed slot differ by $\ln2$ as in [Modular.lean](../scatter/Modular.lean). The slot-dependent common term cancels. At $p_i=1/2$, [`prefix_rate`](Journal.lean) gives
$$
 \delta S_k=\ln2\sum_i\lambda_i b_i(R_k)\delta p_i
           =\frac{\ln2}{2k_{\rm ex}}\,\delta A_{\rm revealed},
 \qquad k_{\rm ex}=\pi/4 .
$$
Here $A_{\rm revealed}$ sums the [complementary interval](../scatter/ECHO.md) prices of the disclosed reports per initial opportunity. The underlying mean price of **all** offered reports is unchanged. A fresh copy of the complementary shutters acts on the three-label code. H's public algebra is classical. A coherent implementation of the modular automorphism on the extended journal is a separate premise.

In fact $S_k(t)-S_k(0)=\ln2\sum_{j\le k}m_j(x_j(t)-1/2)-D(P_k(t)\Vert P_k(0))$. The divergence is a sum of nonnegative binary divergences, even in $t$ on this transfer. The signed finite difference is exactly the derivative. The test verifies the full identity. One must keep the slot when comparing cuts. For an observer who can read each earlier three-way disclosure or wait, distinct slots and distinct answers are pairwise distinguishable. Thus $1+3k$ histories are necessary and sufficient in this one-disclosure class when each slot and waiting have positive probability.

## The failed inclusion and a control

Erase the disclosure slot and substitute a fresh reference answer for waiting. The three-label marginal is precisely the [fixed receiver](../scatter/Split.lean). The total variation between the opposite interventions is $|t|\,|b_0-b_1|$. For enclosing cuts it decreases as $(h_1-h_0)/w$. A restriction cannot increase distinguishability. [`no_decoder`](Journal.lean) gives the elementary proof. On the equal D/B mixtures the probability of any event after a random decoder is $p x+(1-p)y$ with $x,y\in[0,1]$. Its contrast is at most the input contrast. The same argument applies to an effect on the commuting diagonal inputs.

At $3/4$ versus $63/65$ the replacement contrast falls from .022830 to .006576. The gap is at least .01554 over the simultaneous calibration bounds. The nested journal contrast grows from .022830 to .039084 and the relative entropy against its own reference grows from .001325 to .001622 nats. A common pooled clock instead makes the two transfer signs indistinguishable at **every prefix**. These tests exclude a description by the replacement marginals alone. H can always obtain any one of those marginals from its corresponding full prefix by a separate randomized readout.

| Cut | Independent odd and angular forecast | Fixed comparator | H estimate | Count bound |
|---|---:|---:|---:|---:|
| 1/3 | .05949 | .05946 | .05879 | .01203 |
| 3/5 | .11558 | .11551 | .11581 | .01193 |
| 3/4 | .12669 | .12660 | .12541 | .01152 |
| 7/9 | .11615 | .11600 | .11405 | .01345 |
| 7/8 | .07975 | .07941 | .07802 | .01259 |
| 15/17 | .07690 | .07654 | .07424 | .01585 |
| 31/33 | .05287 | .05240 | .05077 | .01488 |
| 63/65 | .03704 | .03646 | .03578 | .01389 |

These slopes are in nats per unit $t$. The forecast uses the separate recorded signs, odd incidence and reference gap. The bound compares the last two estimates, conditional on the calibrated comparator. For $n=2N$ independent stratified draws, write the empirical entropy error as $-(\hat p-p)\cdot\ln p-D(\hat p\Vert p)$. Bound the first term by Hoeffding with range $\ln(p_{\max}/p_{\min})$, and the divergence by $\sum_j e_j^2/p_j$ with Bernstein widths $e_j=\sqrt{2p_j(1-p_j)L/n}+2L/(3n)$, $L=\ln(2000/10^{-6})$. The average binomial variance bounds the stratified variance by concavity. The joint bound covers both signs and all cuts with pilot survival and the inherited clock error except with probability $1.021\times10^{-6}$. The repeated use of the same records needs no independence across cuts.

## Remaining physical test

In inverse-clock coordinates $w\,\delta S_k/\ln2=\sum_i\lambda_i(\gamma-h_i)_+\delta p_i$. Across a complete radial family its slope jumps give the signed shell weights. Stationarity would require the same function for $-w\delta A|_V/(8\pi a^2)$ under the [static geometry and area calibration](../scatter/CUTS.md). For the transfer, its ideal shape is $[(\gamma-1)_+-(\gamma-\sqrt2)_+]/2$. Only enclosing cuts miss the jump distribution. The test exhibits a third interior shell leaving all enclosing readings unchanged. Universal stationarity would require the **independent** area responses to the corresponding elementary variations. The journal gives neither those responses nor the spatial support of the two programs. This construction covers fixed sampling and clock calibrations on concentric cuts. It does not establish consistency of physical regions in all frames.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.inclusion
.venv/bin/python -B -W error -m "$m.journal" --write
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "${m//.//}"
~~~

The [scope verifier](../scopes/verify.py) checks `Journal.lean` together with the [finite relay implication](../survival/BALANCE.md).
