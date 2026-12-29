# Twelve observers test the angle at B

At B’s third receipt the signal arrives from 30. Four sites' paid distances allow the supplied screen angle of 114.64537° in a round space. Bringing in all twelve buyers on the **same** ordinary 96-grant release rules it out: the greatest intrinsic angle on any round sphere lies between **94.0664° and 94.0668°**. A round fit to all 66 lengths requires at least ten spatial dimensions. This counts dimensions of a model of work prices. The observers’ physical space could have varying curvature or a different range calibration.

Allowing curvature to vary gives an explicit [smooth three-dimensional reconstruction of exactly the same ranges](compatible_bulk/README.md), with a separate test for what a probe released at B would do.

### What was measured

Observer 20 releases one job on a bounded Level 202 opening. The initial next-job bids are one grant at B and two at C. The experiment uses all eleven buyers from the [original survey](../../../ow26_closure/retained_source/shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range/README.md) and the separate station 2. Each buys 24 or 96 grants on a matched copy of the post-admission cut. The control lets the same job finish without the extra purchase. Both ends record each surveyed payment. The [native replay](acquire.py) recovers every earlier column and collects the missing peers. The [reader](records.py) recovers all 66 bilateral work lengths and checks the response to funding 2 again when the signal reaches B and C. The 14- and 18-wide patches reproduce all five preparations. The reversed source and blank give distance tables on which the 20 launch misses both detectors.

| B3 preparation | Greatest angle, 24 grants | Greatest angle, 96 grants |
|---|---:|---:|
| Ordinary | 95.1992°–95.1997° | 94.0664°–94.0668° |
| Earlier guide at 115 | 94.7420°–94.7424° | 93.8470°–93.8475° |
| Earlier guide at 23 | 94.7442°–94.7446° | 93.8184°–93.8188° |

These are bounds on the largest angle compatible with shortest arcs in *any* round dimension and the exact work prices. They are numerical enclosures, not statistical errors. All six surveys admit genuinely acute and genuinely obtuse angles. Even allowing **8% independent error on every length** rules out the screen angle on each survey; the ordinary 96-grant result withstands **9%**. These allowances test calibration sensitivity. The 66 pairs share twelve purchases per dose.

### How the other stations restrict a local angle

For a round sphere with inverse radius $s$, the scalar product of the unit position vectors of stations $i,j$ must be $K_{ij}=\cos(s d_{ij})$. Thus $K$ must be positive semidefinite and $s d_{ij}\le\pi$. Conversely a positive semidefinite matrix of this form gives actual unit vectors and shortest distances at radius $1/s$. Its rank minus one is the required sphere dimension.

The [certificate](geometry.py) first excludes $s\ge5/3$ within the shortest-arc domain: already at $5/3$ the sum of the entries is negative, and each entry decreases with $s$. At every smaller $s>0$, the Gram matrix is strictly positive on all eleven independent contrasts $e_i-e_0$. The matrix of these contrasts divided by $s^2$ has a finite flat limit. To certify the whole interval, set $x=s^2$ and $F_q(x)=(\cos\sqrt{xq}-1)/x$ for squared distance $q$. The integral representation $F_q=-q\int_0^1(1-u)\cos(u\sqrt{xq})\,du$ gives $|F_q'|\le q^2/24$. The reader bounds every entry on 48 intervals and checks positive leading minors after subtracting the largest row-sum error. The same limit gives eleven independent spatial directions in the exact Euclidean range model.

For a tight upper bound the reader constructs positive weights $w$ with $w^TKw<0$ just above a certified positive-definite trial. Positivity of each weight makes this exclusion persist at every larger admissible $s$. The largest feasible $s$ exists between these trials by continuity. Its matrix must be singular there, with rank exactly eleven by the contrast test. Thus a ten-dimensional round sphere realizes all 66 prices at the limit, and none of smaller dimension does. No restriction to an open hemisphere is imposed. The separate three-dimensional test fits sites 16, 18, 20, 23 and 25, then checks 27. The sixth site excludes both candidate constant curvatures on every guide and dose, including the negative-curvature solution. [Five-site curvature test](../../../ow26_closure/retained_source/overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories/work_survey/curvature/curvature.py)

For sides $b,c$ incident at B and opposite side $a$, the half-angle formula gives
$$\sin^2(\theta/2)=\frac{\sin(s(a+b-c)/2)}{\sin(sb)}\frac{\sin(s(a+c-b)/2)}{\sin(sc)}.$$
Both factors increase with $s$ because $t\cot t$ decreases on $(0,\pi)$. This turns the two curvature trials into the angle bracket in the table. To allow each length a fractional error $e$, rescale all true lengths by $1/(1-e)$. They now range from the measured value to $(1+e)/(1-e)$ times that value. Even their shortest choice violates the positive-weight test above the original curvature cap. Evaluating the triangle bounds at that cap gives $\cos\theta>-0.41$ at the quoted tolerances. The screen angle has cosine below $-0.41$.

Run `python3 -ISB geometry.py` for the independent certificate and `python3 -IB acquire.py` in the simulator environment to reacquire the [survey books](books.json.gz). [Selection and controls](PLAN.md)
