# Does a change of source energy shift a remote clock?

At 38 Level 13 stations an observer can switch between two compact preparations with the same weak charge and a measured exchange-energy difference. For each station, two other observers read a clock transition under each source preparation. Their four frequency measurements test whether the normalized rate responds to the source-energy switch. Under homogeneous exchange the common inverse-hop gain lies in **[−0.007788, 0.007900]** in the declared exchange units (rounded outward). Opposite imposed gains of +⅛ and −⅛ give intervals **[0.113468, 0.137332]** and **[−0.137185, −0.113342]**. All three intervals include the value used by the corresponding generator. [Individual source comparisons and joint intervals](clocks.json)

## Preparing and reading the source and clock

Bernhard's Level 13 aperture supplies 124 named stations and 171 pairs of facing ports. Both native endpoints enrolled on 145 of those links. All 38 stations whose three mouths have pairwise separations 1, 2 and 3 supply the source in turn. Within this aperture the nearest reachable *other* clock is one or two enrolled hops away, and the farthest is nine to sixteen. Ties use the smaller station address. Every one of the 124 native mouth triples and both ends of all 171 gateways are checked against five material archive shards. [Aperture and reconstruction](clock_sources.py) · [Addresses and archived calibration intervals](clock-aperture.json)

The internal half-swap Hamiltonian $h$ has eigenfrequencies $E_l=(5-\sqrt5)/2$ and $E_h=(5+\sqrt5)/2$ on the two selected modes. Both normalized vectors vanish at all external mouths. On separate copies, an antisymmetric-outcome counter on each of the thirty internal seams measures the isolated source energy. The sum of those thirty frequencies estimates $E_l$ or $E_h$. At source 67108866 the measured energy switch lies in [2.17816, 2.30725]. Its two remote clock observers are 67108867 and 67108913. [Source meter counts and clock banks](clock-counts.npz)

At each clock, prepare opposite and quarter-turn superpositions of its two modes and count down-tag clicks at interior port four. A fifth preparation removes the relative coherence. The archived clocks have 53 exposures and three calibrated lines per station. The new OPH source-switch measurements have 65 exposures from zero to sixteen, with independent binary counts for all five channels at each exposure. The two clock stations use matched copies and the same imposed exposure unit. A local count is an outcome of a port projector on the observer's weak-record Hilbert space. Interference across the four preparations supplies the clock phase. [Released collider clock measurements](https://github.com/muellerberndt/large-defect-collider/blob/07cbee9e6e0e5c94cdf2b09d776673e2adf0bf70/science/compact_frequency_gaps.py) · [OPH source switch and detector](clock_experiment.py)

## What would produce a rate change?

When the two occupied compact modes are on distinct cells, every intercell contact sees zero down-tag amplitude at the mouths. The two-tag exchange generator on this preparation acts as $h_s+h_p$ on source and probe. A source eigenfrequency contributes the same phase to both alternatives of the clock. It cancels in the port probabilities. The full two-tag contact check applies each actual swap to the occupation basis on these homes, including every incident enrolled link and its partner. It verifies all four product energies for every selected source–probe pair. A separate direct time evolution checks a port reading. [Independent full-word tests](test_clocks.py)

For a discrimination control, add $g h_s h_p/d$ to the exchange, with $d$ the aperture's enrolled hop count. The clock's local splitting becomes $\omega_0(1+g E_s/d)$. Changing the sign of the installed interaction reverses the response. A second symmetric control adds $(h_sN_p+N_s h_p)/(8d)$, where $N$ counts weak down tags. On these preparations $N_s=N_p=1$. The clock's splitting changes with distance, while switching the source energy changes only a common phase at the probe. Its measured source gain lies in **[−0.007971, 0.007891]**. One positive source-energy reading therefore does not fix a remote clock response. [Propagation and complete count acquisition](clock_experiment.py)

For source levels $h,l$ and clock homes $n,f$, the measured gain is constrained by

$$
g=\frac{(\omega_{nh}-\omega_{nl})/\omega_{0n}-(\omega_{fh}-\omega_{fl})/\omega_{0f}}
{(E_h-E_l)(1/d_n-1/d_f)} .
$$

Each denominator uses separate seam or archived clock readings. The source-independent contributions to each clock cancel across the two arms. Every clock pair receives its own interval. Intersecting them tests a single common gain on this response law. The measured frequency is in radians per exchange exposure. The test assumes a constant unaliased frequency within each arm and a common exposure standard. Relating this gain to Newton’s constant requires physical rulers, a clock transfer and a law connecting the measured source to their response. [Estimator](clocks.py)

## Uncertainty and replay

The archive and new acquisition each receive tail probability 0.005. For the new counts the simultaneous Hoeffding family covers 197,600 clock proportions, 2,280 single-seam proportions and 76 independently summed seam readings. The acquisition rounds each binary threshold to the nearest multiple of $2^{-32}$ before drawing counts. Each count bank uses an inverse binomial cumulative distribution with a 52-bit uniform midpoint. The fresh tail budget allows for the finite uniform grid by allocating at most 199,880 times 262,145 divided by two to the power 52 to the joint discretization error. The fresh probability intervals include the half-step rounding allowance. The two signed quadratures give a disk of radius $2\sqrt2\,\epsilon$ around the measured phasor. The clock reader rejects unresolved visibility or winding, a varying dephased baseline, and incompatible intermediate exposures. For each proposed frequency, all phase intervals must admit the same initial phase. Checking the intersection of their intercept intervals gives the bounds using every exposure. Frequencies are limited to five radians per exposure for the original clocks and eight in the switch experiment. Confidence is conditional on the independent simulated-copy model. [Stored counts](clock-counts.npz) · [Frequency and control checks](clock_sources.py)

The offline replay regenerates the new counts. To reconstruct the original calibration and the enrolled routes, also supply Bernhard’s pinned checkout and a local directory containing the Level 13 manifest and its five listed archive shards. [Source shard identities](clock-aperture.json) · [Collider calibration source](https://github.com/muellerberndt/large-defect-collider/blob/07cbee9e6e0e5c94cdf2b09d776673e2adf0bf70/science/mouth_classes.py)

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe
python -B -O -W error -m "$pkg.clocks" --reacquire --verify
python -B -O -W error -m "$pkg.clock_sources" --collider /path/to/large-defect-collider --shards /path/to/level13-shards --verify
~~~
