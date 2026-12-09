# How much can a region’s entropy tell an observer about its mass?

An observer outside the six-owner chamber can distinguish two preparations with the same chamber entropy and the same joint readings on its four holders. Their stored energies differ by **0.00364486–0.00364487 contact units**. On an implementable approximation to that pair, observer 203 estimates a difference of **0.00355556** from independent simulated stocks, with a 99% interval of **[0.00320223, 0.00390889]**. These are preparations of the same native contacts and electric stocks. The energy unit comes from their booked contact action. [Counts, input hashes and bounds](result.json) · [Source preparation and original energy calibration](../../row_26/tagged_mass_response/strain_identification/README.md)

## Which records determine the entropy?

Use the stationary minus and plus preparations of owners 52, 40, 55, 20, 228 and 43 on the radius-7,904 cut of release `20261203-electric-seams-v1`. The SHA-256 of the mounted run manifest is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. An independent choice with probability $t$ selects the plus arm. Condition only on completion of the preparation and discard the selector label before readout. Conditioning on the label would give a different entropy. The previous proof gives identical joint instantaneous stock and incident-flux distributions for the four holders on the entire line. Histories with interventions can distinguish the arms. [Matching proof and quotas](../../row_26/tagged_mass_response/strain_identification/result.json)

The full chamber energy has 30 distinct stationary levels. At receiver 203's fifth local mark, three calibrated one-contact settings on separate copies give a matrix of rank 30 on those level populations. Hence all populations and their Shannon entropy in nats can be reconstructed from these observer comparisons. On this registered two-arm family there is also a shorter inference. A single distribution of 203's signed seam readings gives the mean central squared flux. Its increase divided by 18 gives the energy increase, exactly $t\,0.004631015910\ldots$. Thus its expectation determines $t$ and the calibrated chamber entropy function. A finite count interval for this contrast gives an interval for $t$. The source selectors were already known when this analysis began. [Calibrated exterior effects, ranks and sector](../../row_26/tagged_mass_response/remote_calorimeter/README.md)

Let $p^-_i,p^+_i$ be the stationary populations, $d_i=p^+_i-p^-_i$ and $p_i(t)=p_i^-+t d_i$. Every population is positive. With the natural logarithm,
$$
 S(t)=-\sum_i p_i(t)\log p_i(t),\quad
 S'(t)=-\sum_i d_i\log p_i(t),\quad
 S''(t)=-\sum_i d_i^2/p_i(t)<0.
$$
Independently measured energy increases along this entire line. The entropy slopes are +0.06151325 and −0.09115128 nats per unit mixing weight at the two ends. The unique maximum occurs at $0.388328<t<0.388329$. The baseline $t=0$ and a unique second weight $0.787055<t<0.787056$ have exactly the same entropy. Absolute chamber entropy and all four instantaneous holder readings together therefore fail to identify the energy on these allowed preparations. The entropy slope also vanishes along this direction at the maximum while the energy slope stays positive.

The finite bank uses the dyadic probability 103161/131072 on new virtual copies. This changes the ideal entropy by less than $2.3\times10^{-9}$ nats relative to baseline. The registered dephasing and rounded quota allowance gives trace distance at most $T=\sqrt{30}\,10^{-8}+15/2^{32}$ per arm. The finite-dimensional entropy continuity bound $T\log 29 - T\log T-(1-T)\log(1-T)$ gives less than $1.227\times10^{-6}$ nats per arm (at most $2.46\times10^{-6}$ nats total with dyadic rounding). On each preparation 203 bins $2^{25}$ simulated independent runs. The signed-bin variance score detects the positive energy gap. This checks the receiver’s sensitivity. The fine entropy bound comes from the calibrated instrument and the known preparation, without inferring nine-decimal entropies from these finite counts. [Finite entropy continuity bound](https://doi.org/10.1088/1751-8113/40/28/S18)

## A finite target for an area experiment

With equal odds for the two input arms, the chamber gains $S(1/2)-[S(0)+S(1)]/2=0.01861551$ nats of information about which input was used. Even the earlier 14-bin receiver counts alone certify at least 0.00020308 nats at 99% coverage for the virtual readout. For those counts the empirical total variation is 698157/33554432. A two-sample Hoeffding bound simultaneous over all $2^{14}$ bin subsets gives a lower bound 0.02015366 on true total variation. For equiprobable arms, Pinsker's inequality bounds their mutual information below by half this squared distance. Processing chamber records through the same instrument cannot increase the information. All instantaneous four-holder comparisons carry zero arm information for this ideal mixture.

If an independently qualified equal-proper-volume ball has this chamber entropy as its matter term, and its three preparations each satisfy $|S(t)+\eta A(t)-K|\leq e_t$ with a common ceiling $K$, the area at $t=1/2$ must lie below the mean endpoint area by $0.01861551/\eta$, up to $[e_{1/2}+(e_0+e_1)/2]/\eta$. First-order stationarity at one reference does not establish these three finite saturation bounds. A proper volume, proper boundary area, the identification of the reference modular stress and the coefficient $\eta$ require independent measurements or matching theorems. The equal-entropy example leaves the equilibrium entropy first law intact and places no sign or magnitude on native curvature. OW-26 and OW-27 remain Open. [Fixed-volume premise and Einstein tower](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) · [Source-stress identification on a two-word interface](../../row_26/tagged_mass_response/source_stress/README.md)

## Reproduce

From the RER root, run the following. The first program isolates the simple roots of the integer action's characteristic polynomial with exact rational endpoints and evaluates their spectral-projection traces and logarithms by outward interval arithmetic. The second uses an independent archive builder, direct diagonalization, the actual detector and two-endpoint charge conservation to check the result. Both use the same immutable input snapshots and registered selectors.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.gravity_submissions.region_entropy.experiment --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.gravity_submissions.region_entropy.reviewer
```

Pass `--run-directory` with the mounted `observations/level202-r7904` directory to the first program to check the native input rows against the full release.
