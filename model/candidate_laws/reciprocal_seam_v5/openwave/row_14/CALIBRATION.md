# Two nine-home preparations and one parked companion

[Use of these inputs](README.md) · [Stored readings](nine_meter.json) · [Matrices](../../base/nine.py) · [Line reconstruction](profile.py) · [Spectral argument](../row_13/CALIBRATION.md#numerical-scope)

This note holds the calibration of the two line preparations N and P. Use the [ten occupied homes](../row_13/README.md) with both exterior readings zero, and replace the last exchange by a wait throughout. Four matched counts make a sweep, in the order (6,2), (7,1,5), (4,0), (3). The tenth home holds an upper for N and a lower for P, so the first nine have charge zero or +1 in units of e. Each sector has 252 layouts with five colour components. The hold, the timing and the coherent line preparations are supplied.

On separate copies stopped before each visit, add the squared cuts divided by 108 and π/2 times each active odd frequency. The [stationary price](../row_13/CALIBRATION.md#the-conserved-price) F is conserved on this calendar. Write the sweep factor of a line as exp(−iq).

| Preparation | Least F | Next F | q at least F | Least F with symmetric colours |
|---|---:|---:|---:|---:|
| N | 3.153180 | 3.510380 | 2.152652 | 1.027988 |
| P | 2.963475 | 3.987064 | 2.165413 | 1.163751 |

The last column repeats the minimum on the fully symmetric colour tensor with two of each colour. It reverses the order of the two prices at the same stocks.

**One relative phase.** Prepare the equal coherent sum of the two lowest lines, with no record of the choice. Wait n sweeps, then run the first three matchings with the last exchange restored. The last home counts lowers at count 4n + 3. With rates a, b, c, d at relative phase factors 1, −1, i, −i,

    Z(n) = (a − b + i(d − c))/2 = Z(0) exp[i n (q_N − q_P)].

The contrast |Z| is .007290 and the phase moves by −.012761 per sweep. The difference of the two prices is .189704, so the prices do not give this phase. Copying the preparation label removes the contrast.

**Numerical scope.** The [residual argument](../row_13/CALIBRATION.md#numerical-scope) applies in each sector of 1,260 columns. Every ratio r of residual to nearest chord is below .005, and below 2 × 10⁻⁷ on the two least columns. The visit norms add to less than 23, which allows 70 r + 10⁻⁸ per price. All other prices clear the listed second price less .001. Allow .0001 on the least price and .00002 on reported binary effects. Receipt integers use billionths. [profile.py](profile.py) reconstructs both lines by inverse iteration from the stored phase and requires a one-sweep residual below 10⁻¹¹.
