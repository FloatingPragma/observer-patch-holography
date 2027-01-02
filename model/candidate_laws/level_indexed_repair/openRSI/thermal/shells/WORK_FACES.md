# Stored work predicts two faces and their angle

**2a and 2b · OW-26 and OW-27 · conditional physical interpretation.** On the 1477 load experiment, two local job tests predict a difference of squared heights measured by four other observers. Fix the volume and one edge of their statistical tetrahedron and the mean job count also predicts the two face areas separately and their angle. These are comparisons across matched trials, using the [squared disagreement ruler](FIRST_SIGNS.md). No mechanical mass or gravitational area calibration is assumed in computing them.

## Two separate measurements

Use [the private additions](THIRD_GRANT.md) to the 186-job purchase on 265 loads, bounded Level 202, placement zero, before top-up. On two restored copies give one more unit to 1350 or to 1852 respectively. Score $y=1$ if 1350 immediately pays 1471 and $z=1$ if 1852 immediately pays 1719. Each test uses its own copy. A job means one issue before the payer next receives funds, matched at the recipient.

On another copy spend three units outside and then two at the meters as in the original assay. Use the three orderings of the 2136, 2136, 3647 grants and the [detour through 1721](PAIRED_RELEASE.md) starting at 1854 instead. Each listener reports whether it received a payment by the final clearance on its own book. Silence uses the supplied end of the experiment. Both terminal listeners are silent until the last two grants.

| Listener | New receipt from | Measured bit on all four programs |
|---|---|---|
| O = 2285 | none | 0 |
| I = 1993 | 2136 or 1854 | 1 |
| J = 1598 | 1475 when reached | $y$ |
| K = 900 | 809 when reached | $z$ |

These four relations hold on all four preparations at both intake priorities. The laboratory matches copies and supplies weights. This is a retrospective prediction on [archived words](outside_work.json.gz). The [reader](work_faces.py) takes the source bits from the local challenges without reading the private funding labels.

## What the work count fixes

Give $(y,z)=(0,0),(1,0),(0,1),(1,1)$ probabilities $a,b,c,d$ respectively. The mean extra work is $W=b+c+2d$. Let squared distance be the fraction of trials on which two listeners disagree. This is ordinary squared length for the vector of their differences multiplied componentwise by square roots of the trial weights.

Write $r=|JK|^2=b+c$, $g=4A_{OJK}^2$, $h=4A_{IJK}^2$ and $v=36V^2$ for tetrahedron volume V. Since $J,K$ have squared lengths $b+d,c+d$ from O and inner product d, their Gram determinant gives $g=(b+d)(c+d)-d^2$. Complementing the bits exchanges a and d. Hence

$$
g=bc+rd,\qquad h=bc+ra,\qquad
\boxed{\frac{h-g}{r}=1-W}\quad(r>0).
$$

The last expression is the squared height from I to the line JK minus that from O. It survives every redistribution of the single-job cases between the two sites, including mixtures of the four routes. It does not determine either height alone.

The three-vector Gram determinant gives $v=(a+d)bc+rad$. For $0<r<1$ the extra information in a fixed edge and volume yields

$$
d=(W-r)/2,\qquad a=1-r-d,\qquad
g=\frac{v+rd^2}{1-r},\qquad h=\frac{v+ra^2}{1-r}.
$$

Project $O-J$ and $I-J$ perpendicular to JK. Their inner product multiplied by r is $-bc$ and their squared lengths multiplied by r are g and h. Thus the interior dihedral angle obeys $\cos\theta=-bc/\sqrt{gh}$ where $bc=g-rd$. A nonzero volume makes this an ordinary three-dimensional angle.

## Two equal-volume comparisons

Both enrollments have $r=4/7$ and $v=17/343$. The fractions below come from the work tests and are checked independently using only the four listeners for the geometry.

| Weights $(a,b,c,d)$ in fourteenths | W | $196g$ | $196h$ | $\cos\theta$ |
|---|---:|---:|---:|---:|
| 4, 6, 2, 2 | 6/7 | 28 | 44 | $-3/\sqrt{77}$ |
| 5, 4, 4, 1 | 5/7 | 24 | 56 | $-2/\sqrt{21}$ |

**Cost and route controls.** The five detector grants change the source. The last two cause $2y+6z$ transfers. The entire measurement takes $87+4y+246z$ transfers, plus two on the detour. A single job thus gives 91 or 333 transfers before adding the detour. Replacing I with 1721 would collapse that vertex onto O on all three 2136 programs, while giving the original tetrahedron on the detour. Omitting the final test collapses J and K onto O. The work reading alone selects neither the detector nor the ruler.

Run **python3 -IBS work_faces.py** here. The replay checks all 680 enrollments in fourteenths, including degenerate limits without dividing by zero, and rechecks the signed contacts. Equal statistical volume across enrollments has yet to be identified with fixed physical volume. The [mean gravity comparison](MEAN_FIELD.md) also needs a registered displaced boundary, directional coverage, an energy scale and optical signs on the same preparations. The angle here compares reports about work. It does not measure light bending.
