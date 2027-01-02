# Can eight readers use these groups as exact distances?

**Level-indexed repair v0.1 · 2b · Complete Level 0.** The final law remains open. On opening 63454 the [paired books](pairs.json.xz) confirmed each entry below for three marks in both directions under either intake priority. Count the groups between the original mark and the first returned report. The issue counts were three times these numbers.

| Reader | 3 | 9 | 21 | 17 |
|---|---:|---:|---:|---:|
| 6 | 1 | 1 | 1 | 3 |
| 12 | 1 | 3 | 3 | 5 |
| 4 | 3 | 1 | 3 | 1 |
| 22 | 3 | 3 | 1 | 5 |

The [first design](GEOMETRY_PLAN.md) missed a solution. Without 22 a line works. Put 12, 3, 6, 9, 4 and 17 at −2, −1, 0, 1, 2 and 3. Put 21 at zero with a unit delay whenever it reports or relays. Keep all other delays zero. We [added 22](EIGHTH_PLAN.md) before the new opening. [The checks](readers.py) keep both tests.

## Exact group intervals

Take positive scales $s_u$ and nonnegative reporting and relay delays $a_u,b_u$ at each reader. Suppose the table $D$ represents exact shortest static round trips in a smooth Riemannian optical geometry. Write $R_{uv}$ for its symmetric distance in round-trip units. For each tested pair require

$$
 s_u D_{uv}= R_{uv}+a_u+b_v,\qquad
 s_v D_{uv}= R_{uv}+a_v+b_u .
$$

Write $z_u=a_u-b_u-s_u$. Subtraction gives $z_u-z_v=(D_{uv}-1)(s_u-s_v)$. The unit entries connect all eight readers, forcing all $z_u$ equal. The larger entries also connect all readers, forcing one scale $s$. Averaging both directions gives $s D_{uv}=R_{uv}+w_u+w_v$ where $w_u=(a_u+b_u)/2$.

Let 6 be the centre. Pair the three inner readers 3, 9 and 21 with outer readers 12, 4 and 22 respectively. The reading from any outer reader to another pair's inner reader is three. The route through its own inner reader and 6 has three readings of one. The triangle inequality therefore forces both internal delays to vanish and equality all the way along this route. Repeating for each pair gives three inner points at distance $s$ from 6 and distance $2s$ from each other.

Suppose the centre has a smooth neighbourhood without a boundary, and shortest segments to each of the three points exist. Fix any one segment per point. Each pair concatenates to a minimizing path through the centre. Two such rays must start in opposite directions. Otherwise the short corner in a normal neighbourhood can be shortened. Three unit directions cannot be pairwise opposite. This excludes the stated exact interpretation in any dimension.

## Finite resolution

Put the three inner readers one unit from 6 along rays 120 degrees apart in a plane. Put each outer reader two units along its own ray and 17 three units along the ray through 9. Multiply all lengths by $49/50$. With zero waits, all sixteen distances lie strictly between $D-1$ and $D$. This follows by checking squared lengths in the basis of two rays, with squared norm $x^2+y^2-xy$. Thus an instrument rounding up to the containing group permits this flat solution.

This comparison distinguishes two timing assumptions on exactly the same data. The [ten-reader test](RING.md) checks rounding on a fresh opening. Neither test identifies the observed group rate with a physical standard.
