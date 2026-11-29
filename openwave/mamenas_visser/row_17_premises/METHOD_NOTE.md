# OW-17 method note

**Scope**: A six-level Mamenas–Visser simulation measures daughter-resolved clock gaps, continued cooling and composition-dependent pulse work on the specified formed material. Physical isotope separation, intrinsic levels and halo decay remain open.

For a parent admitted at the specified dimer, let $T$ count fresh cold-receiver visits to first emission, $p$ be the single-visit transfer probability, and $w_j$ be the initial weight of the emitted line. If every miss preserves the next hazard and an emitted quantum stays in its store, then

$$
\Pr(T>t)=(1-p)^t,\qquad \Pr(T=t,j)=w_jp(1-p)^{t-1},\qquad \mathbb E[T]=1/p .
$$

The formation probability multiplies each of these conditional weights to give the per-launch record. In the separate matched pulse test, $N$ is the number of marks, $b$ the number of upper colours and $\delta$ the independently measured single-colour response. The joined and split arms share the same clock and pulse.

$$
\Delta(N,b)=\langle H\rangle_{\mathrm{split}}-\langle H\rangle_{\mathrm{joined}}
=\delta(1-b/N),\qquad
\frac{\Delta(N,b)}{\Delta(2,1)}=2(1-b/N).
$$

The computed formation weight at the specified dimer is 1/384 per original start. On the heralded pair both cross-comparison signs are retained. Each cold offer takes the emitter’s excitation with probability 1/2, independent of its low/high label. The hot receiver and remaining daughter sum to three low-gap units on each emitted record. On a miss the next offer has the same hazard. A cold emitter cannot reheat against fresh cold stocks in this clock basis. Hence P(T > n) = 2⁻ⁿ, E[T] = 2 visits and the original-start weight of emission by visit eight is 85/32768. Weakening the comparison changes the hazard. In the separate joined/split pulse the excess equals δ(1−b/N) for b upper colours among N marks, with δ = 0.36273893 in reference-gap units. The mixed two-mark anchor therefore bounds every gain by twice the deuterium threshold.

The distinct daughter-selected gaps are 0.880437 and 1.760873 radians per reference visit. Each observer resolves them in its own simultaneous counting intervals. For the low gap the intervals are [0.84373, 0.92135] and [0.83995, 0.91691]. The registered gate also requires nonzero admission, the expected sharp hazard, continued cold output and exact matched-fragment laws. The broad count bound for the complete stored bin family is below 0.003511 per unit-range reading.

First exit from a monitored ring could reverse. The new endpoint is a quantum in a separate cold store, and the same emitter stays cold on every later visit. [Preceding source and review](PREVIOUS.tar.gz)

In instrument.py, formation retains every first refusal, commissioned calibrates the three clock modes, direct_history propagates monitored receiver histories and pulse_read compares the matched four-port pulse. In inventory.py, growth builds the compact N-mark source. In measure.py, pulse_threshold_trial applies the single physical calibration. DaughterRecords.lean verifies the finite survival and clock identities. The two low/high labels are calibrated on one reference edge. [Formation](reading/instrument.py#L13) · [Clock modes](reading/instrument.py#L50) · [Pulse read](reading/instrument.py#L86) · [Ramsey reads](reading/instrument.py#L110) · [Emission effects](reading/instrument.py#L135) · [Survival histories](reading/instrument.py#L180) · [Inventory](reading/inventory.py#L47) · [AME trial](reading/measure.py#L73) · [Complete source attachment](source.tar.gz) · [Exact instrument and related public simulator](SIMULATOR.md)

Observers may also ask whether *any* joint reading of all material, invariant under every offered ordinary and retained comparison, could distinguish these preparations. The shared proof reduces each invariant effect to a function of the total number of sector-one tags. Two nonparallel spin rotations per port and a positive rate of tag exchange suffice on the connected graph. The earlier two simulated stations resolve those conditions at simultaneous 99% counting coverage on the cell, and the finite source supplies repeated cell and gateway operations on the federations. This characterization includes correlations across all sites. The row’s clock, external work stores, signs and histories have additional recorded variables. The full proof, failed aligned-axis control, all calibrations and the finite incidence checks are in the source archive. [Exact sources and digests](SOURCE_MAP.json) · [Executable evidence](source.tar.gz)

The separate Codex colour reviewer checked the finite equations, altered instrument and the missing physical clause. [Independent verdict and bound version](REVIEW.md)

An independently identified isotope, its intrinsic separation and excitation energies, and a halo-specific outgoing product and lifetime still require a common calibrated source. [Physical criteria](CLAUSES.md) · [Outcome-sensitive choices](CHOICES.md) · [Clean replay](VALIDATION.json)
