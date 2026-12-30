# Where did the work in the signed X catch arrive?

Six receivers outside the catcher can distinguish a deposit at X from an equal total divided among its three neighbours. With X working, each exterior door records a mean excess of **1/6 receipt** after the 1940 catch. With X held, all six excesses are **zero**. One grant at D, tested on separate copies with the same doors, predicts all six catch readings before using the X standard. The other two neighbours give the same prediction independently. [Original flight and signed calibration](../../CATCH.md) · [Local books](books.json.gz)

### Two measurements of the same preparation (2a, 2b)

Stop the native flight immediately after D pays the vacant X = 32676889. D = 32676894, L = 32676876 and R = 32676866 each have two exterior receiving doors. Hold those same six listeners on every copy. Allow D, L and R to pay on both settings. Let X pay on the open setting and hold its payments on the other. Each listener counts its new receipts following the stop, including the priming receipts. The two long-flight circulations and both short B launches give the same excesses. Both diversions to N and both dark preparations give zero. These comparisons use each receiver’s own book, with no conversion between their clock rates. [Native acquisition](acquire.py) · [Independent reader](read.py)

| Preparation relative to the matched blank | Each of D’s two outer doors | Each of L’s two outer doors | Each of R’s two outer doors |
|---|---:|---:|---:|
| 1940 catch, X open | 1/6 | 1/6 | 1/6 |
| 1940 catch, X held | 0 | 0 | 0 |
| One D grant, X open | 7/18 | 1/18 | 1/18 |
| One D grant, X held | 1/3 | 0 | 0 |
| Three X grants **or** one at each neighbour, X open | 1/2 | 1/2 | 1/2 |
| Three X grants, X held | 0 | 0 | 0 |
| One grant at each neighbour, X held | 1/3 | 1/3 | 1/3 |

The fractions are exact differences of integer counts divided by the number of equally represented settings. Four common priming grants per worker make its last holding one. On the open setting add 0–17 further grants at L and 0–2 at R in all 54 combinations. On the held setting add 0–2 at each of L, D and R in all 27 combinations. Each trial is a fresh copy. The comparison blank matches the four initial ready doors and starts with one resident at each neighbour and a vacant X. The reader pairs every issue with its receipt, reconstructs the doors from the local prices and payments, and checks that every arm ends with exactly the same distribution of final working doors as its blank. Both physical collars give identical local books.

### Predict a whole exterior current without fitting the catch

Let $Y^o_u$ and $Y^h_u$ denote the six measured excesses for a grant at $u$ on the open and held settings. For each of the three neighbours $j$ the actual catch satisfies

$$Y^o_{\rm catch}=3(Y^o_j-Y^h_j),\qquad Y^h_{\rm catch}=0.$$

The equality holds at every receiving door. Over the balanced copies every extra full turn pays once per door. A leaf sends one third of its admissions to X on either setting. Opening X releases that third to the six receivers, whose response to an X admission is the same whichever leaf provided it. This explains the three held predictions and the open-only ambiguity in the table. Any common linear weighting of the six doors, including unequal gains of either sign, preserves the predictions. If such a wiring assigns the open readings $-3$ to X and $-1$ to D, it must assign **zero** to the held D preparation. Thus an assigned charge of $-1$ at D survives this intervention only if there is another contribution or a change of the meter. The older eight-worker signed detector is a different mounting. This experiment does not assign its weights to these six doors.

For any additive mixture supported on these four stations let $U$ be the total open exterior excess and $V_j$ the two held-setting exterior excesses summed at leaf $j$. The initial work at that leaf is $3V_j/2$. The work at X is $U-3\sum_j V_j/2$. Each additional grant permutes the measured terminal door configurations and adds the same mean outlet column. The reader checks every configuration and each of the four grant locations. This proves the inversion for **any number of ordinary admissions** on the matched input. Giving those grants at the outset or clearing between them gives the same ticket counts. Indeed, before any station could issue more often than in a completed clearance, it would have received at most the completed number on each incoming edge and already spent its completed total, leaving at most one resident. It could not issue again. Comparing two clearances in both directions gives equality.

The same inversion applies to real nonnegative amounts if their detector responses add on this calibration. The native trials test integer grants; a fractional charge with a different coupling need not pay a fractional share of the work. If each electric third paid an equal positive third of the calibrated work, moving even one third from X to a neighbour would produce at least **2/9** held exterior excess in total, compared with the observed zero. Three components sharing the same X response still produce the observed panel, as does a single whole product. An independently measured electric coupling to the constituents remains the premise for counting electric thirds. [Unresolved single and multiple gauge assignments](../../SPLIT.md) · [One remote witness on the six-site intake](../README.md)

Run `python3 -IBS read.py` to verify the paid books and their optical prefixes. Run `python3 -IB acquire.py` with NumPy for both native collars.
