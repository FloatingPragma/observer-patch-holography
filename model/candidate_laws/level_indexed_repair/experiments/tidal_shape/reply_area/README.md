# Can A’s replies select the clock for the entropy comparison?

**2a and 2b · One release on each prepared path.** A gets three replies in eight attempts. These predict two entropy slopes and the squared work area **5/21** on a later tour. Three checks of the work ruler select which receipts to count, without assuming an entropy maximum.

This is a retrospective test on the [Community path](../../../openRSI/community/path/README.md). The supplied apparatus has five working stations T–P–A–B–C, absorbing sides and one opening surplus at T. A opens a trip on a receipt from P. The three readers compare the last numbered doors they used before each entrance, matching issues and receipts by direction and ordinal. The separation and 21-trip cycle are proved for that apparatus. There is no random draw or later grant.

## A’s forecast from entrances 28 through 48

A records eight attempts at B and three replies, so $r=3/8$. Let $s$ be C’s replies per B attempt. If $t_i$ counts complete three-door turns, then $r=t_B/t_A$, $s=t_C/t_B$ and $3t_B=t_A+t_C$. Thus A predicts $s=3-1/r=1/3$.

| Inside readers | Last door crossing outward | Exterior completions without / with that crossing | Entropy slope |
|---|---|---:|---:|
| A | A to B | 8 / 5 | $\ln(8/5)$ |
| A and B | B to C | 3 / 2 | $\ln(3/2)$ |

The allowed exterior pairs B,C exclude the one mutual last payment. Three of the eight remaining pairs have B pointing back to A. Likewise one of C’s three choices points back to B. A crossing forbids that reply as a last door. Thus the lost fraction of completions equals the corresponding measured return fraction $f$ on this path.

Each admissible triple occurs once per tour. An inside word with $d$ completions has frequency $d/21$. For a two-sided change of the inside frequencies, the entropy derivative per unit increase in crossing probability is therefore $-\ln(1-f)$. This is a derivative at the measured reference. A complete next tour repeats the reference and supplies **no nonzero perturbation**.

## What the other notebooks must show on entrances 49 through 69

Ground all exits from A,B,C together, including A’s return to P. Keep their numbers distinct. The [work ruler](../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/work_area/README.md) counts complete turns per input unit. The balance matrix has diagonal 3 and adjacent entries −1. Its inverse $G$ gives the inner products of the three displacements from this mathematical ground. Eliminating C then B gives $a=1/(3-r)$, $b=r+ar^2$, $c=s+bs^2$ and

$$
G = \begin{pmatrix} a & ar & ars \\ ar & b & bs \\ ars & bs & c \end{pmatrix}
=\frac1{21}\begin{pmatrix} 8&3&1\\3&9&3\\1&3&8\end{pmatrix}.
$$

The door order and the supplied path also predict these numbers. The checks use different entries in the books, with no independent random samples.

* Choose A’s exit just before its B door in cyclic order, B’s only exit and C’s lowest numbered exit. From station $i$, follow the recorded last doors until reaching an exit. The fraction ending at the selected exit at $j$ agrees with $G_{ij}$ in all nine cases.
* A bond is present if either end last paid the other. AB and BC occur 11 times each. Their displacements have squared lengths $11/21$ and inner product $-4/21$ along A to B to C. Their joint count is five, giving the predicted squared parallelogram area $(11^2-4^2)/21^2=5/21$.
* All 21 distinct spanning trees occur once each. Their common frequency equals $\det G=1/21$, the squared parallelepiped volume. [Bond and volume rule](../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/README.md)

## A clock test independent of entropy

Give each trip weight $h$ plus $u,v,w$ per payment B→A, A→B and B→C respectively. Require nonnegative coefficients with positive total $W$. Let $M$ be the weighted exit frequency matrix and $p$ the weighted AB bond frequency. A single work interpretation requires three residuals to vanish,

$$
W\begin{pmatrix}
 M_{AB}-M_{BA}\\ M_{BC}-M_{CB}\\ M_{AA}+M_{BB}-M_{AB}-M_{BA}-p
\end{pmatrix}
= D\begin{pmatrix}u\\v\\w\end{pmatrix}.
$$

Summing the 21 triples gives just two matrices over all 108 door orders, each occurring 54 times,

$$
D=\begin{pmatrix}0&-3&0\\1&0&-1\\4&5&6\end{pmatrix}
\quad\text{or}\quad
\begin{pmatrix}0&-3&-3\\-1&0&0\\6&5&-3\end{pmatrix}.
$$

Their determinants are 30 and 24. Thus only P entrances survive in this family. Counting all A receipts gives $u=h>0$, failing reciprocity between B and C by $1/24$ in magnitude. This selects a sampling rule conditional on those work identifications. It assigns no elapsed time.

**Limit on an area response.** Even for unrestricted weights, if every tree frequency continues to mean the squared volume of its three bonds in one geometry, the weights must stay uniform. Each tree changes basis from the three ground displacements by a matrix of determinant ±1, by successively removing leaves. All 21 squared volumes must therefore agree. This holds to first order too. At fixed volume a change $\delta$ in A’s crossing fraction forces at least one of its five tree frequencies to miss the old volume by $|\delta|/5$ or more. A nonzero physical response needs evidence beyond reweighting this fixed set of readings. Proper area at fixed proper volume, a gravitational source and a prediction for motion or light remain open.

Run `python3 -IBS read.py` here. The [reader](read.py) checks the [archive](../../../openRSI/community/path/books.json.gz) at Level 2 and two bounded Level 202 placements, two seeds and both inlet orders. All 12 later tours pass. All 12 short releases fall below one tour. A second source at C breaks the return-gap condition in all 12 controls.
