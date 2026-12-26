# Can the third advance distinguish the two rate rules?

The [pilot](odds_pilot.json) on experimental Janus Balance gives 22,146 positive and 8,574 negative reset comparisons. The first advance of A gives 771 positive and 6,917 negative products. These are the only inputs to the [calibrated prediction](odds_prediction.py). Janus remains the reference and the final law is unknown.

Use the intervals in the [plan](ODDS_PLAN.md). They give $0.42078<g<0.46281$ and $2.42223<\alpha<2.57072$ in the principal convention. The table covers the complete rectangle. Round outwards. A zero count predicts one on all three comparisons.

| Hand and rate | First advance | Second | Third |
| --- | ---: | ---: | ---: |
| A, both rates | [−.8415, −.7522] | [.1316, .4160] | [.1413, .5541] |
| B with 7, logarithmic | [−.8657, −.7857] | [.5620, .8463] | [−.5497, −.0317] |
| B with 4, logarithmic | [.4087, .5502] | [−.1483, .0169] | [.3139, .5061] |
| B with 7, linear | [−.8100, −.7045] | [.3264, .6126] | [−.0909, .3540] |
| B with 4, linear | [.2044, .3697] | [−.0604, .1522] | [.8520, .9631] |

The reserved comparison is the third advance on B with 4. Both alternative rates use the same calibration on A. The formula for each rival is fixed. No B phase or held reading may be used for adjustment. The intervals propagate reading noise within the specified sign model. They do not address a change of apparatus or the ambiguity of extra windings.
