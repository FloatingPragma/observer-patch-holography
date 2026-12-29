# One catcher separates the interaction site from both entrances and all exits

On the six-station pilot survey, outside observer **D (32676880)** receives a larger fraction of launches at the interaction site **U (32676884)** than from any mixture of the two proposed incident sites and the three exit sites. Among all 64 yes/no subsets of the six outside catchers, the single outcome D is the only one with this strict ordering. It separates both incoming preparations on the same calibration. [Paid survey and incident controls](incidence/BEARINGS.md) · [Pilot and science books](incidence/books.json.gz)

| D catches from the named site | F | P | U | J | L | R |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All 729 initial door lists | 0 | 33 | **83** | 57 | 0 | 0 |
| 320 lists with acyclic previous doors | 0 | 24 | **56** | 24 | 0 | 0 |

Each interior entry counts the one terminal receipt of a freely released pilot on each enrolled opening. F, L and R are terminal labels; a registration already there gives D zero by the calibration convention. Both receiving priorities give the same table. The conditioned row uses the supplied opening information. The receiver’s count on the full panel uses only delivered pilot outcomes.

**Source discrimination.** The total variation distance from U’s detector distribution to any probability mixture of these five endpoint distributions is at least $26/729$ on the full survey, or $32/320$ in the conditioned survey. These are the differences in the single event “D catches.” For example, if a mixed full-panel source is known to draw only from U and the five endpoints and its D frequency is $p>57/729$, at least $(729p-57)/26$ of the mixture must come from U. Enrollment uses the same pilot-door distribution at each launch. The pilot and science shots are different preparations.

**Bearing test.** For a free two-prong momentum interpretation with fixed straight bearings, let $I$ be either F or P and let $X,Y$ be the two exits. With positive momentum magnitudes absorbing the track lengths, $U-I=m(X-U)+n(Y-U)$, so U must be a convex combination of $I,X,Y$. D’s frequency at U strictly exceeds the three endpoint values for **every** guide pair. Consequently the same free tracks cannot also represent this measured frequency as an affine spatial coordinate. Even a scalar whose sublevel sets are convex would fail. Extra affine coordinates or a different positive transverse scale preserve the contradiction.

On the F-to-U exposure ending at L and R, one of the two settings that gave the illustrative massive fit, all three endpoint values are zero. If each calibrated scalar value may shift independently by at most $\delta$, a common affine interpretation already requires $\delta\ge83/1458$ in full-panel probability units, or $\delta\ge7/80$ on the conditioned panel. For the entire menu, the strict peak in the table persists for errors below $13/729$ and $1/20$ respectively. A nonlinear detector response to actual positions can have a local maximum. The measurement constrains the use of this receiver as a bearing coordinate; it assigns no mass or charge. [Projected bearing fit](incidence/BEARINGS.md#how-two-selected-settings-simulate-a-mass) · [Two-target inverse](../INVERSE.md)

Run `python3 -IBS detector_coordinate.py` here. It reads the original terminal tickets, tests both priority rosters and all 64 subsets, and checks the named science settings. [Independent reader](detector_coordinate.py)
