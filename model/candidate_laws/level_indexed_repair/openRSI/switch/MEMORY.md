# What does N still owe after receipt fourteen?

**2a and 2b · Level 202, placements 5/1 and 6/−1.** W, P and Z agree on a pair of signed currents with nine possible addresses. At the same registered cut N can already tell whether it has one or several payments left to issue on that command. With the next command fixed, the two histories at each address predict different local readings. **N can distinguish all 18 cases within two more receipts.** If only incoming payments count, nine cases suffice.

## A comparison with both terminal readings fixed

Take three consecutive addresses from the [leaf measurements](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/README.md) at W (32670721), P (33363969) and Z (33358343). At the centre N (33358336) count fourteen new receipts per interval after the commissioning payment from W. Include intervening issues in the local word. The commissioning payment is N's second lifetime credit. Match the books by interval number. No equality of time units or simultaneity is used.

Let the first two addresses be $(0,1)$ and $(0,0)$. Fix the upcoming donor pair to NN. The last address is $(0,0)$ in all three cases.

| Preceding pair | Issues still due at the middle cut | N's first two outgoing slots after the cut |
|---|---:|---|
| WP | 1 | 01 |
| PZ | 1 | 01 |
| ZW | 5 | 20 |

This is one of 18 out of 81 transitions where even the two preceding addresses leave both possibilities. The preceding command and the middle address together determine the outstanding issues in **every** case. Holding both commands and the middle address fixed therefore removes the split. The extra information concerns work left over at a receipt boundary. It makes no claim of additional memory after all the payments of a command have settled.

## Forecast first, then open the controller's list

Use the [short calibration and two longer tours](FORECAST.md). Write $x$ for the middle address, $b=0$ for one outstanding issue and $b=1$ for several. The [reader](memory.py) enumerates the [fixed command rule](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/replay.py) for nine addresses, both possible incoming tails and sixteen choices of donor pair. For each address there are precisely two possible tails, each a fixed string of outgoing slots. The next fourteen-receipt word starts with this string. It ends before the tail of the next command.

N can predict $(x,b)$ **at the seventh receipt of the preceding interval**. All 240 distinct prefixes through that receipt in the 288 cases give a single answer each. At six receipts, 21 prefixes still have two answers and nine have three. No upcoming donor label enters the prediction.

Check $x$ against the three leaves. Check $b$ by counting issues strictly between receipts fourteen and fifteen on N's clock. These counts include any new issues from the next command.

| Middle addresses | Short, possible counts | Long, possible counts |
|---|---|---|
| 00, 10, 22 | 1, 2, 3 | 5, 6, 7 |
| 01, 11, 20 | 1, 2 | 3, 4 |
| 02, 12, 21 | 1, 2 | 4, 5 |

At 00, 192 of 2,304 paired windows and 32 of 256 independent windows give the long reading per placement. The seventh-receipt prediction identifies all of them. The replay also predicts the complete frequency table of the next fourteen-receipt word and the next address and bit for each input. All 20,736 paired windows and all 2,304 independent windows agree on each placement. These are exact counts for the enrolled tours.

Finally open the recorded donor lists. For every $x$, preceding pair $p$ and upcoming pair $q$ there are exactly $w(p)w(q)$ windows, with $w$ the [supplied ticket multiplicity](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/README.md) for that drive. Each observed next word and output agrees with the prediction for its particular $q$. **For each fixed $q$** the 18 inputs give 15 different prefixes through the first new receipt and 18 through the second. This checks each command separately. The tours were scheduled in advance. They do not establish that N can choose a command independently at this cut.

## How much memory does the comparison require?

As in [the nine-address test](PATHS.md#all-nine-inputs), use one device per drive. All preparation information must go through its input. Allow arbitrary mixed quantum inputs and any fixed measurement, including a sequence with internal memory. A controller giving the detector extra information about the preceding command can invalidate this bound.

First average over $q$ with its ticket weights. For each input the device must reproduce the distribution of the requested report. Call a report exclusive when it occurs for just one of the inputs still in consideration. Remove inputs with an exclusive report and repeat.

| Local report at N | Distinct reports | Inputs removed at successive rounds | Minimum dimension |
|---|---:|---|---:|
| Through first new receipt | 39 | 12, 6 | 18 |
| Through second new receipt | 54 | 18 | 18 |
| First five entries | 42 | 15, 3 | 18 |
| Fourteen incoming payments only | 74 | Nine addresses, each with an exclusive report | 9 |

For each removed input choose a vector in its support detected by its exclusive positive effect. Zero probability kills the support of each remaining input. Applying these effects in order to a proposed linear dependence sets every coefficient to zero. The incoming-only control has identical reports and next labels at either bit for fixed $x,q$. For every row a diagonal encoding with one coordinate per distinguishable class attains the bound. It can draw a command and update to the corresponding next class. The archive check covers adjacent commands.

**One extra preparation suffices to test the earlier nine-dimensional fit.** Keep the nine original pooled inputs. Add just the long histories at 00, identified from the prior record. A report exclusive to short 00 in the second row still picks out the original pooled 00. The other eight pooled inputs likewise have exclusive reports. The added preparation then requires a tenth independent vector. The same argument gives exactly $9+k$ dimensions on adding the long preparations at any $k$ addresses. This is conditioning on histories, without a new microscopic intervention.

**Stability.** Through the second new receipt let $F_i$ sum the effects exclusive to input $i$ in the exact table and let $G=\sum_i F_i$. The exclusive masses $a_i$ are nine copies each of $1/2$ and $3/4$. With total variation error at most $\epsilon<1/30$ per input, the correct exclusive mass is at least $a_i-\epsilon$ and the wrong exclusive mass at most $\epsilon$. Conditional on selection the correct fraction is at least $1-\epsilon/a_i$. The [normalized measurement on the support of G](TRINE.md#a-test-that-also-covers-mixed-quantum-inputs) bounds the sum of these fractions by the input dimension. Thus $d\ge18-30\epsilon>17$.

## What changes if the next command can be chosen?

Keep only the first two **entries** and the next address. [Averaging over commands](TRINE.md) admits a 15-dimensional quantum description on the independent drive. Now require the same input encoding to answer either of two specified commands. For each command the next address permutes the nine starting addresses. The two entries distinguish the short and long histories for every address except 02 on WN and except 21 on PN. Thus some setting separates each pair of inputs with certainty. Its distinguishing effect is identity on one support and zero on the other. All 18 supports must be mutually orthogonal. One setting alone has only 15 different reports if the first donor is N and 17 otherwise. Two settings are minimal.

The tabulated answers therefore distinguish agreement on pooled observations from agreement on responses to specified choices. To make the latter a physical intervention test, prepare the same histories and choose WN or PN independently after registration, with no extra channel from the preparation. A coherent phase preparation and the origin of outcome probabilities remain open.

Run **python3 -IBS memory.py** and **python3 -IBS trine.py** in this directory.
