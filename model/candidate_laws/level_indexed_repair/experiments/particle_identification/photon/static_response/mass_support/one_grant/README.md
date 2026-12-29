# A single grant reaches the same outlet at different dates from its two neighbours

Four releases produce a [signed circulating difference](solenoidal/README.md) on this guide while matching ordinary net work on every ring bond. A [single open bond](bridge_amplitude/README.md) also tests an amplitude prediction independently of the unknown path phases.

On Level 202, observer **32670726** eventually recorded **56 of 320** releases from either mirror source. Its own independently paid clock distinguished the two. On the earliest possible two-contact flight, **55** arrived from source **33358336**, compared with **21** from **32676864**. The difference recurred on complete Level 1 at observer **17**, with sources **7 and 9**. Every trial released exactly one science grant. [Level 202 tickets](level202.json.gz) · [Level 1 tickets](level1.json.gz)

For equally likely sources, guess 33358336 on an early arrival and 32676864 on a later arrival. That correctly identifies **90 of the 112 delivered grants (45/56)**. Including all launches, the equal number of misses for either source leaves **177/320** correct. No rule using the catcher's entire 16-tick book does better on this ensemble. The odds refer to equally weighted preparations; the final catch count alone gives even odds.

### Preparation and clocks

Give one resident to each ring site. Use the same 320 ready-door arrangements for **each** of six sources. Enumerate all $3^6$ possibilities and retain those for which following the *last-used* door from any station eventually reaches the rim. For each source the observed final-door map permutes all 320 arrangements. No source gets a preferred opening. These are prepared ensembles on the near ring. [Earlier single-release survey](../../../../joint/exit_charge/cyclic/levels/README.md)

Fund motor 32670723 (22 on Level 1) for 16 full turns. Its first payment to the catcher triggers the admission of one grant at the chosen ring station. The motor has no neighbour on the ring. The rim holds incoming payments. Only one science station is eligible at a time until that grant exits, and both ends of every contact record it. In two schedules the motor takes a full turn before or after each science payment. In a third, it gets only one payment before each science payment and the catcher receives a tick every third motor issue. The gate is the catcher's next designated **motor receipt**; every earlier science receipt is counted. The experiment imposes these service and launch permissions. No conversion to seconds is used.

All **11,520 trials** were executed by the native service, comprising 320 openings, six sources, three clock schedules and two levels. Each archive deduplicates repeated books and retains the full journal index for every trial. All three schedules trace exactly the same individual science paths on a given level. The normalizations below match between levels. [Acquisition](acquire.py) · [Independent standard-library decoder](read.py)

### What one-grant flights say about diffusion

At clearance, the six source-to-catcher totals are **144, 56, 24, 16, 24, 56**. The full six-catcher matrix divided by 320 is the inverse of the independently checked ring operator $A=3I-\mathrm{adjacency}$. At the first catcher, weight the six separately enrolled source counts by each of the [three cosine patterns](../paid_modes/README.md). The terminal contrasts are **320, 160 and 128**, giving gains $1/2,1/4,1/5$ at $x=2,4,5$. This is a signed comparison of separate, single-grant trials. Every paid count is nonnegative.

Let $R_x=1-C_x(\text{gate})/C_x(\text{clearance})$. A common positive diffusion clock would give $R_x=\mathbb E[e^{-xT}]$ for $T\ge0$, hence $0\le R_5\le R_4\le R_2\le1$ and $R_4\ge R_2^2$. Unknown common clock scale and common timing jitter preserve these inequalities.

| Motor permission | Gate, before motor receipt | $R_2$ | $R_4$ | $R_5$ |
|---|---:|---:|---:|---:|
| Full turn before science payment | 3 | 9/20 | −1/10 | −3/8 |
| Full turn after science payment | 2 | 9/20 | −1/10 | −3/8 |
| One motor payment before science payment | 2 | 17/80 | 3/8 | 13/16 |

With full turns, even the first science contact overshoots the final signed response in two modes. Rotating the sources by one station gives the same normalized overshoots on these two schedules. The divided clock reverses the required ordering; at this gate its rotated residuals are **−17/160, 81/80 and 13/16**. The two-contact mirror comparison closes before motor receipt 4, 3 or 2 respectively. Each individual unsigned count grows or stays constant.

The static positive-spectrum implication still applies under its [stated representation](../README.md). The individual flight dates exclude the specified common positive diffusion response even with a single moving grant. They also resolve a handed transient associated with the guide's cyclic door order. Identifying electromagnetic propagation or the intrinsic helicity of a photon requires a corresponding field or polarization measurement on the travelling excitation.

The [three-catcher follow-up](three_clocks/README.md) tests whether separate emitter and detector delays explain directional timing. The [mirror-opening control](reflection/README.md) locates where the guide stops mirroring a single flight.

A [second release on the continuing guide](second_release/README.md) tests what an extra clock interval changes about the next catch.

Run `python3 -IBS read.py` here to check every bilateral book. In the scientific environment, `python -IB acquire.py` replays all 11,520 trials.
