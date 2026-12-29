# Earliest hits across a single open bond test a coherent scalar amplitude

[Doubling the loop perimeter at fixed sphere level](size/README.md) reduces the probability-product difference from $1/320^2$ to $1/103680^2$. Counting the recurrent openings predicts both results.

**The first detected counts at two outlets of the blocked ring give cross products 64 and 63.** A common stationary scalar amplitude followed by direct square-law detection requires equality, whatever the unmeasured phases on the paths. The result holds over the 320 recurrent openings used for the original static response. Giving all 729 independent door openings equal weight instead admits a scalar amplitude matching the *entire* arrival histogram. The selection of recurrent openings changes the comparison. [Level 202 bilateral books](level202.json.gz) · [Complete Level 1 books](level1.json.gz)

### 2a, 2b · Two paid clocks behind one bridge

Keep ring station 5 (32676864) empty at launch and hold it throughout. A payment there fills the vacancy and stays; its book contains zero outgoing payments on all trials. One resident remains at each of the five working ring stations. The separately restored launches from 0 (32670721) and 1 (33358336) each add one science grant. To reach either output they must cross 1→2. Station 2 can pay outlet 33363974 and station 3 can pay outlet 33360903. All rim stations hold incoming payments. The experiment enrolls misses and every payment stopped by the vacancy. On the original 320 openings the actual science books trace precisely the old free paths up to the first contact with the vacancy or an outlet. [Original single-source archive](../README.md)

Distinct motor stations 33363971 and 33360898 each pay one tick per science interval on the first clock setting. First take one motor receipt at each outlet; that pair of marks triggers admission of the sole science grant. Then run full motor turns before each science payment. On the second clock setting reverse the motors’ service order and allow two ticks per science payment at the first outlet and three at the second. A separately funded direct hit at each outlet calibrates one interval locally; the blank gives the same pilot but zero science. Every science hit occurs at its opening mark plus the stated clock rate times the recorded number of transfers. These are supplied service permissions; no shared elapsed time in seconds is inferred. [Acquisition](acquire.py) · [Plan](PLAN.md)

| Source → outlet | Counts on successive occupied intervals, 320 recurrent openings | All 729 openings |
| --- | --- | --- |
| 0 → outlet of 2 | 3: 8, 5: 5 | 3: 27, 5: 9 |
| 1 → outlet of 2 | 2: 21, 4: 21, 6: 5 | 2: 81, 4: 54, 6: 9 |
| 0 → outlet of 3 | 4: 3, 6: 2 | 4: 9, 6: 3 |
| 1 → outlet of 3 | 3: 8, 5: 8, 7: 2 | 3: 27, 5: 18, 7: 3 |

Both clock settings agree at complete Level 1 and on two bounded Level 202 collars. Each entry counts one dated arrival against all source launches, without conditioning on successful passage. In particular the entries are deterministic enumeration totals; the one-count difference between the two products is an exact comparison on this finite menu.

### Why taking squared amplitudes cannot remove the discrepancy

Let $H_{ds}(z)$ be the causal single-excitation amplitude from source $s$ to detector $d$ in the calibration interval. Suppose a common linear, time-translation-invariant apparatus carries one complex forward amplitude across the cut. The paid books certify the single contact available to the science work. Applying this assumption to a field requires that it too has no hidden path through the vacancy or the exterior. On the initially quiescent right side every locally detected amplitude is then $D_d(z)B_s(z)$ where $B_s$ is the **total** forward input across the bridge. Reflections and repeated crossings can change $B_s$. The two sources still drive the same two right-side responses $D_d$. Local temporal filters, fixed propagation phases and source filters can be included in these factors. This gives the power-series identity
$$
H_{20} H_{31}=H_{21} H_{30}.
$$
Under direct time-resolved Born detection each per-launch count probability at interval $n$ is the squared modulus of the corresponding amplitude coefficient. Local fixed detector efficiencies or source intensities cancel between the two products. Different hidden output channels summed in intensity, a temporally smeared intensity meter or an initial excitation on the far side would change these assumptions.

In either nonzero power-series product its *earliest* coefficient has exactly one summand. Its squared magnitude is the product of the two earliest intensities without any interference term. Both products here first occur at interval six. In common count units their squared magnitudes would have to be $8\times8=21\times3$. The last occupied intervals also add equally and the last products agree. No unmeasured phase or late tail can repair the first coefficient while those early zeros and readings hold. If a common absolute uncertainty of $e$ counts is allowed in each of the four positive first-bin readings, their product intervals stay disjoint for $e<1/40$, since $(8-e)^2-(21+e)(3+e)=1-40e$. This bound presumes the preceding bins really have zero support. With finite detection thresholds an earlier unresolved amplitude can contribute to later products.

**Control and scope.** Across all 729 openings, each source’s second-outlet counts equal one third of its first-outlet counts delayed by one interval, at every date. Choose a nonnegative amplitude coefficient equal to the square root of each first-outlet probability. Multiplication by $z/\sqrt3$ then returns the full second-outlet amplitude for either source. This realizes the measured bins with a common scalar transfer. Also, on *each fixed opening*, at most one of the two outputs catches either of the two restored single-source launches. The two-by-two impulse table for that opening can therefore be realized with only one nonzero response row, even in the recurrent ensemble. Mixing opening-dependent intensities gives the observed recurrent discrepancy. This test excludes one common coherent scalar transfer for the ensemble; its failure does not require a second polarization or establish photon identity. [Observer-only verification](read.py) · [Three adjacent receivers and a linear reading](../three_clocks/interior/PLAN.md)

Run `python3 -IBS read.py` to verify the times, source strands and bounds using the four existing book archives. Run `python3 -IB acquire.py` with the simulator dependencies to reacquire the two clocks on both levels and both Level 202 collars.
