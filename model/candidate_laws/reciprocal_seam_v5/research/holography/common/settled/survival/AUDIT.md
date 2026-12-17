# A direct AC sign replay of the survival relay

[Plan](PLAN.md) · [Direct sampler](audit.py) · [Independent checks](test_audit.py)

**2a · Observer comparison.** On a six-interval ladder, starting at 3, ask whether the path visits 1 before 4 **and** then reports at least four visits to 4 before stopping at 5. This requires the trajectory, including its order and returns. With 18 extra survival steps the exact prediction was .1509984 and the simulated result **.1506348** on 8,192 paths. With all $2n^2=72$ extra steps the prediction was .1509982 and the result **.1445313** on 512 paths. Reflection gave .1385498 versus .140625. Hoeffding half-widths .024 and .095 cover the large and small banks respectively with joint failure probability below .00063. The reflection probabilities overlap at this precision.

**2b · Interpretation.** This tests the chosen relay on simulated AC marks, including the fresh survival test at every step. The selection rule, equal-angle grid, boundary, clock gate, dilution and action normalization are supplied apparatus. Agreement verifies a finite response conditional on these choices. It does not identify the stations with physical shells.

## Actual sign cost

Use v5 World job `20261216-v5-r13952-02` shot 0 fork 204, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [registered eight-home check](../scatter/path.py) verifies the [site extract](../returns/sites.json) SHA-256 `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. AC means 1600534730 and 1600534731. The archive fixes the contact. The long tapes are simulated follow-ups. From either sharp neutral placement the [native AC turn](../sky/sky.py) gives both answers with probability $1/2$. Mark after each turn. Consecutive outcomes are independent even without resetting the initial seat. AC advances one, CA retreats one and AA or CC waits.

From the present setting propose one step and continue with $d$ new steps. Reject at the first touch of 0 or 6. On success apply **only the first step** and use a fresh independent string at the updated setting. Stop the actual path at 5. Count every pre-step visit including waits. Batches of independent proposals at each possible setting improve speed. All marks made for unused proposals are charged. The simulation draws binary placements only, with no precomputed rates or sampled occupation law. For example the first rejection from 1 was

```
AC CC CA CC AC CC CC CC AC AC CA CA CC CC CA CA
```

The replay includes six initial strings per setting and generation depth, their batch costs, the offered, accepted and used counts, and the digest of all raw AC answers in generation order. At seed 202612171359 these give SHA-256 `61787863e33173d24757c87b3831166fadaa69ef17a6c1562ee25383d819dfc7`.

| Purpose | AC answer pairs | Used walk steps |
|---|---:|---:|
| Reference survival calibration at depth 18 | 13,291,931 | — |
| Depth 18 walk | 24,498,564 | 579,014 |
| Reflection | 552,792 | 552,792 |
| Depth 72 walk | 83,853,292 | 35,944 |

The 244,393,158 sharp AC turns have mean total excess $244393158\,k$ in the chosen exchange convention $k=\pi/4$. The separate clock calibration used 4,904,696 answers. Source encodings, reference ballots and clock setup costs are separate. A relay step has a markedly different cost from one turn.

## Exact prediction without a matrix inverse

Count surviving prefixes of length $d$ by starting with one empty string at $i$ and appending each of AA, AC, CA and CC to every surviving endpoint count. Discard contacts with 0 or 6. Write $h_i$ for the total and $g_i=h_{i-1}+2h_i+h_{i+1}$ for length $d+1$. At depth 18 the first three $h_i$ are 12270301822, 21252634831 and 24540341500. On an accepted step the forward fraction is $h_{i+1}/g_i$ by counting continuations. Symmetry gives stationary mass $\pi_i\propto h_i g_i$.

The chance of reaching 1 before 4 from 3 is $R_3/(R_1+R_2+R_3)$ with $R_i=1/(h_i h_{i+1})$. Indeed conditioning on the first accepted step gives the same current $h_i h_{i+1}(f_i-f_{i+1})$ on each edge for the hitting probability $f$. Each visit to 4 starts a fresh chance $h_5/g_4$ of stopping immediately. Every other step returns to 4 almost surely by finiteness and positive transitions. Thus multiply the first probability by $(1-h_5/g_4)^3$ for the joint test. The expected visit counts $v_i$ from start $a$ follow by counting net crossings down from $v_5=0$,
$$
 v_i h_{i+1}/g_i - v_{i+1}h_i/g_{i+1}=\mathbf 1_{a\le i}.
$$

| Depth 18 | Mean visits at 1, 2, 3, 4 |
|---|---|
| Start 1, forecast | 6.4641, 12.9282, 12.9281, 6.4641 |
| Start 1, direct | 6.4003, 12.8571, 12.9471, 6.4459 |
| Start 3, forecast | 3.2321, 9.6961, 12.9281, 6.4641 |
| Start 3, direct | 3.1830, 9.5438, 12.8396, 6.4636 |

## Admission and kernel control

At depth 18, independent prefix banks with 131,072 starts per setting per bank estimate the stationary weights from the products of two survival frequencies. The reference $T$ is the reciprocal measured next-step death fraction among prefix survivors, 15.24783 in this draw. This defines a refreshed hazard normalization. It equals mean residual lifetime at quasi-stationarity. A fresh uniform launch has another lifetime. The measured disagreement-rate ratios on the [paired clocks](../scatter/REDISTRIBUTION.md) were .96852, .86651, .71041, .50402.

Use $M=4096$ histories per launch and terminal class, active or blank. The report probabilities depend only on whether the carried answer is active. The two active labels are pooled for this test. Compare opposite assignments for transfer and equal assignments for loading. These are the two endpoints of the affine response, equivalent in expectation for the weak reading to differencing smaller symmetric shifts and dividing by the shift span. Draw actual station ballots on those cohorts. At dilution $w=1/2$, supply $B_i=\operatorname{round}(2MkT\pi_i/w)$ fair reference ballots. For active and blank visit counts $A_i,C_i$, measured clock gate $N_i$ and fair replacement after refusal, the conditional mean satisfies
$$
 E[q_i]-1/2=\frac{N_i(A_i-C_i)}{2(B_i+A_i+C_i)}.
$$
The measured weak reading is $(q_i-1/2)(B_i+A_i+C_i)/(w B_i)$. The distinction matters because repeated visits can outnumber reference ballots.

Take the difference $h$ of the two weak readings, divide by the nominal aperture $\cos(x_i/2)$ and take consecutive drops per increase in $-2\cot x_i$, $x_i=i\pi/6$. The [flux identity](Flux.lean) predicts the long-survival factor $\sin(\pi/6)/(\pi/6)=3/\pi$.

| Response on edges 1→2, 2→3, 3→4 | Transfer | Uniform loading |
|---|---|---|
| Exact finite prefix at depth 18 | .47746, .47747, 0 | .47746, .47747, .95494 |
| Direct admission records | .46018, .46056, .01858 | .47866, .40706, .96594 |
| Reflected walk, same reference hazard | .33989, .76017, .00599 | .34532, .69381, 1.44895 |

On the same visit counts, replacing the calibrated gate by unity gives .25955 on the outer loading edge. Charging a unit count instead of $k$ gives .74695 there. These are descriptive sensitivity checks. The precise statistical test here concerns the joint path event. The [larger experiment](relay.py) handles calibrated uncertainties.

From the repository root, run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.survival
.venv/bin/python -B -W error -m "$m.audit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_audit"
```
