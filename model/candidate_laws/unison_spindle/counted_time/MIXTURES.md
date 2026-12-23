# Can changing the clock rescue the two comparison counts?

**Even unrestricted positive clock increments cannot rescue a fixed nonnegative mixture of the three tested counts over five consecutive intervals.** This result concerns the [eight Level 2 histories](README.md) of Unison Spindle and Loom. It uses no assumption about a duration per gap, synchronization between homes, relative speeds or light range. The final law remains open.

[Exact numbers](mixtures.json) · [Calculation](mixtures.py) · [Checks](test_counted.py)

## 2a · Observer measurements

Receivers 0 and 319 compare the commitments at versions 1, 9, 17, 25, 33 and 41 of one home. Do the same at every home. Count individual events, [local pairs and first arrivals](PAIRS.md) separately, with the same open interval conventions throughout. The five short counts at any given home are identical because the parent table repeats.

Allow two ways to combine the three readings.

* Each centre can use its own nonnegative gain for each of the three counts.
* Alternatively give each **source** its own three nonnegative gains. An event or local pair belongs to its home. A first arrival belongs to its sender. Apply these gains before summing the contributions to each centre's interval.

The gains stay fixed over the window. Their values may depend on the complete record. The result also allows sums of these two prescriptions. It does not cover an arbitrary matrix of gains indexed jointly by centre and source, or gains that change with every version.

## 2b · Shared evidence

Write $S_i$ for the repeated short reading at centre $i$ and $L_i$ for its long reading. Require positive durations $a_{i1},\dots,a_{i5}$ and $b_i$ with
$$
 b_i\ge\sum_{j=1}^5 a_{ij}.
$$
Equality covers an additive clock. The inequality also covers time separations defined by the longest proper time between the tips in a common domain, since five successive causal journeys can be concatenated. Require the six readings to be within one sixth of $C_i$ times the fourth power of the corresponding duration, for some positive $C_i$ common to those six readings.

Each short duration then satisfies $a_{ij}^4\ge6S_i/(7C_i)$. A zero short reading already contradicts the requirements. Otherwise
$$
 L_i\ \ge\ (5/6) C_i b_i^4\ \ge\ (5/7)\,5^4 S_i .
$$

Check the opposite inequality on a single unit of each permitted gain, with all other gains zero. For a centre gain this counts at that centre. For a source gain sum its contributions across all centres. The table gives the **smallest** $5^4\sum_i S_i/\sum_i L_i$ over the 320 choices in each case.

| Gain belongs to | Events | Local pairs | First arrivals |
| --- | ---: | ---: | ---: |
| Centre | 9.8818 | 1.5358 | 1.4040 |
| Source | 9.8818 | 1.5358 | 1.4371 |

Values are rounded down. Every column exceeds $7/5$. Even the closest comparison, the first arrival count at centre 15, gives $14438502942500/10283230998323$. Multiplying the strict inequalities by any nonnegative gains with at least one positive and adding violates the required inequality summed over centres. The calculation checks that summing each channel by sender and by centre gives the same total at both lengths.

This follow-up used the existing layout to explore different lengths and numbers of pieces. It is an exact obstruction for the specified window. With only four successive intervals of eight gaps, the corresponding first arrival test excludes none of the individual centre gains at this tolerance. That shorter test alone is inconclusive.

The [two-scale obstruction](README.md) permits time-dependent weights on individual events but bounds clock drift. Here the readings must repeat while the clocks may vary freely. Neither argument tests every possible decoder.

~~~sh
python -B -m model.candidate_laws.unison_spindle.counted_time.mixtures
~~~
