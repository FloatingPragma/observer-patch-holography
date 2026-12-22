# Can a localized packet with many momenta carry the measured rest mass?

A spread of momenta is compatible with a particle having a rest mass. We tested every two-rail packet initially supported in 64 contiguous sites of the same charged guide, including mixtures and preparations correlated with external references. After 4,096 freely accepted ticks, the analytic upper bound on returning to the launch interval is **0.01559%** on both original bookings. A direct finite-matrix calculation gives a largest possible return probability below **$9.52\times10^{-9}$**. The latter number is a numerical operator norm. The analytic bound below is independent of numerical singular values. These results limit stationary localization at this resolution on the two homogeneous guides. [Protocol](PROTOCOL.md) · [All conditional counts and refusals](results.json) · [Original charged tag](../README.md)

| Original guide, 4,096 ticks | Largest compact-to-compact probability, numerical | Smooth packet, station A / B hits in launch window | Parked control, station A / B hits in launch window |
| --- | ---: | ---: | ---: |
| Fixed level 13 | $9.2895\times10^{-9}$ or less | 35 / 36 | 4,294,371,902 / 4,294,371,850 |
| Independently reoriented | $9.5144\times10^{-9}$ or less | 34 / 18 | 4,294,364,377 / 4,294,366,204 |

Each reading used $2^{32}$ launches at each station. The fixed smooth source has an initially symmetric momentum distribution and a fair mixture of incoming rails. Both stations resolve nearly half the launches in each ballistic front. The two parked stations recover all admitted packets. Acquiring and holding a position on this guide changes the transfer operation. The table describes agreed two-time measurements, conditional on survival and with the original denominator retained. [Independent Fourier check](test_transfer.py)

## The finite implication for arbitrary compact sources

Let $P$ project onto a 64-site interval, including both rail outcomes. Write $C$ for the measured normalized diagonal coin and $S$ for the free two-tick shift. For an even accepted tick count $t$, the complete transfer is $(CSC)^{t/2}$. Both $S$ and $C$ preserve norms. The two straight paths of $S^{t/2}$ have moved by $+t$ or $-t$. At the two tested stops neither path intersects the launch interval, and neither has wrapped around the ring. Hence $PS^{t/2}P=0$.

Replacing one coin at a time and using the triangle inequality gives

\[
  \lVert P(CSC)^{t/2}P\rVert
  \le (t/2)\lVert CSC-S\rVert
  \le t\lVert C-I\rVert
  =2t\lvert\sin(g/2)\rvert,
\]

where $g$ is the booked angle per tick. Squaring bounds the probability of a hit back in $P$ for every initial preparation supported there. Tensoring the maps with an idle reference preserves their operator norms. Convexity covers mixtures. For an initial probability $1-\epsilon$ inside the window and an amplitude bound $b$, the terminal window probability is at most $(b\sqrt{1-\epsilon}+\sqrt{\epsilon})^2$, capped at one. This follows by splitting a purification into its two initial position sectors. [Finite contraction inequality](WindowEscape.lean) · [Registered shift and measured coin](../../../observer_metrology/electron_inertia/README.md)

The numerical calculation propagates both basis impulses over their full finite support. Translation gives every matrix element between two sites of the window. The squared largest singular value of this $128$ by $128$ matrix is the maximum probability over all compact input packets. The independent test uses the original guide’s Fourier transfer in a periodic box large enough to avoid wraparound. Ballistic traveling packets, different local media and experiments with external confinement have different localization criteria. [Acquisition and reconstruction](__main__.py)

From the RER root, run the read-only replay with `OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_02.charged_localization.window_transfer --check`.
