# The work ruler predicts four last-payment readings

On **2,048 independently prepared bounded Level 202 trials**, all **31 registered frequency checks passed**. The 16 complete four-bond patterns differed from their forecasts by at most 1.25 percentage points. The 15 nonempty subset frequencies differed by at most 1.85 points. Both satisfy the five-point allowance frozen before the first trial. Each observer at 1, 2, 4, 6 and 9 received one grant and actually made a payment. A bond reads yes if either endpoint's **last** issue went to its partner. The two books identify that transfer by the sender, door and ordinal. [Registered design](PLAN.md) · [Frozen numerical forecast](forecast.json) · [Paid records](books.json.gz)

| Last-payment bond | Forecast yes | Observed yes out of 2,048 |
|---|---:|---:|
| 1–2 | 68.96% | 1,441 |
| 1–4 | 66.14% | 1,373 |
| 1–6 | 69.06% | 1,389 |
| 2–9 | 68.94% | 1,418 |
| All four | 17.12% | 376 |

When 1–2 read yes, 1–4 read yes on **902/1,441 = 62.60%** of trials, against 61.96% predicted. When 1–2 read no, the corresponding values were **471/607 = 77.59%** and 75.43%. The sign of the weaker association between the disjoint bonds 1–4 and 2–9 remains unresolved by these data. Conditioning on 1–4 changes the forecast probability of 2–9 by −1.56 percentage points and the sample frequency by +1.41 points.

Station 1 must last pay 2, 4 or 6. The chance of all three bonds reading no is therefore exactly zero and the count was zero. Independent bonds with the same forecast marginals would give **66.6 empty centres** on average. Peripheral issues also have actual opposing receipts. On trial zero, 9's eleventh debit went to 20 through door 1. The fourth issue on that contact matches 20's ninth credit. [Reciprocal ticket reader](observed.py)

### From work prices to probabilities

All 6,426 working registers on this opening have one resident unit. An extra unit follows the native cyclic doors until a collector absorbs it. With no vacancies, the rotor-routing correspondence identifies recurrent last-door configurations with spanning trees oriented toward the common collector. Distinct doors to that collector count as separate edges. Each donor's cleared purchase permutes the trees, so the five-grant exposure preserves their uniform distribution. Wilson's loop-erased walks prepared that reference distribution using equal probabilities per door and seed 20261230. The experiment measures the probability conditional on this preparation. Establishing which reference a spontaneously evolved observer samples would require separate evidence. [Holroyd and colleagues, rotor-routing on finite graphs](https://arxiv.org/abs/0801.3306) · [Lyons and Peres, *Probability on Trees and Networks*, chapter 4](https://rdlyons.pages.iu.edu/prbtree/)

Write $D(u,v)$ for the limiting **squared** paired work range and $G=(3I-A)^{-1}$ for the inverse of the grounded contact Laplacian. The purchase theorem gives $D(u,v)=G_{uu}+G_{vv}-2G_{uv}$. For oriented bonds $e=(a,b)$ and $f=(x,y)$ the work readings give

$$
K_{ef}=[D(a,y)+D(b,x)-D(a,x)-D(b,y)]/2.
$$

To see why this predicts a detector, multiply each selected bond's weight by $1+t_e$ in the graph's spanning-tree count. By the matrix-tree theorem the ratio to the original count is $\det(I+\operatorname{diag}(t)K)$. Expanding the tree weights, the coefficient of $\prod_{e\in S}t_e$ is precisely the probability that every bond in $S$ is present. Expanding the determinant gives that coefficient as $\det K_S$. Inclusion–exclusion gives each exact four-bit pattern. The frozen reader encloses every numerical determinant using integer residual bounds on the grounded Green columns. [Large-purchase theorem and graph certificates](../../../../../work_range/limit/README.md) · [Forecast calculation](forecast.py)

### Controls on the ruler and the ensemble

On the four-station aperture the recorded last issues cover **all 54 recurrent signatures**. One specified centre bond, a specified pair, and all three occur with exact probabilities $5/9$, $7/27$ and $1/9$. The determinant reproduces every one of the eight pattern counts. [Exhaustive paid census](../README.md)

On bounded Level 202, inserting the earlier finite purchases directly into the determinant gives the following purported probabilities for the forbidden empty centre. The nonzero answers, including negative ones, show why the finite surveys need their limiting calibration. [Finite purchases](../../../../../work_range/README.md)

| Grants per buyer | Blank opening | Opening after 96 grants at 0 |
|---|---:|---:|
| 24 | −0.0038078 | +0.0054675 |
| 96 | +0.0013917 | −0.0006022 |

Run `python3 -IBS compare.py` for the forecast, frequency, finite-purchase and four-station comparisons. Run `python3 -IBS observed.py 0` to inspect the five last tickets from trial zero. In the simulation environment `python3 -IB acquire.py` repeats the prepared draws and native settlements. The measured connection is between an operational work ruler and joint observer probabilities on a specified finite ensemble. Proper range, physical area and a source of gravitational acceleration remain separate comparisons.
