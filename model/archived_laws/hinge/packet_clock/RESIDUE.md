# Read the clock through a signal using eight low bits

[Predictions](RESIDUE_PLAN.md) · [Code](residue.py) · [Replays](residue_trial.py) · [Receipt](residue.json) · [Every home without a launch label](GAP.md)

**1 and 2a · OPH-09.** The ordinary [Hinge](../README.md) reversal changes the odd sums enough to spoil the [two-frequency comparison](INTERLEAVE.md). The same sums still carry a recoverable count. This protection concerns earlier and later windows in the same journal. The final law remains open.

## Why the low bits survive

Let $A$ be the signed incoming matrix and $M_t$ the [raw triple sum](FIELD.md). Write $X=4A^2$. Eliminating the even arrivals from the wave gives $M_{2j+1}=P_j(X)M_1$ with

$$
P_0=1,\quad P_1=27+X,\qquad P_{j+2}=(18+X)P_{j+1}-81P_j .
$$

Since $X^4=0$ modulo 256, only four terms matter. The first four polynomials are monic in consecutive degrees. A single home can therefore recover the four local entries of $X^r M_1$ modulo 256 by back substitution. The receiver never constructs $A$. Each retained term depends on launches at most $2r+1\le7$ contacts away, since $M_1=AM_0$. An ordinary reversal that restores the signs and changes only remote counts leaves these bits alone forever. This holds regardless of how large the changed raw words become.

For an odd initial sum divide by it modulo 256. The remaining moments are multiples of 4, 16 and 64, so at most $64\cdot16\cdot4=4096$ cases remain. The [independent check](test_residue.py) expands $(1+9t)/((1-9t)^2-Xt)$ by powers of $X$. For each of the sixteen shifts from 0 to 15 take the next seven consecutive entries on the odd subscription. Over this finite class the least Hamming distance between shifts is three. One arbitrary replacement is correctable at fixed gain. For normalized moments $(1,12,16,0)$ the six-entry distance falls to two and shift 16 aliases zero on seven entries. These are limits on that larger algebraic class. The same choice of moments has yet to be established on a settled sphere.

## Why four entries suffice in the bearing experiment

In the [periodic frame](FIELD.md) the listener lies at an even-even site. Write $a$ for the sum of the three incident signs after making the first sign positive. Up to a common odd factor the possible initial entries for $(M_1,BM_1)$ are

$$
(a,-2(a+1)),\quad a\in\{-1,1,3\},\qquad B=A^2+3I.
$$

Indeed, write the four launch signs on the other half as $s_{00}=1,s_{10},s_{01},s_{11}$. Then $a=1+s_{10}+s_{01}$. On this quotient $B$ gives minus twice the two axial shifts. The neighbouring values add to $(s_{10}+1-s_{11})+(s_{01}+s_{11}+1)=a+1$. Here $B^2=8I$, so the next odd sum comes from $15+4B$ and successors from the recurrence above. All sums stay odd.

The test compares every pair of four-entry windows at shifts zero through eleven for each of the three starts. For windows $u,v$ and any position $j$ an odd gain matching that position must be $u_j/v_j$ modulo 256. Count the unequal cross products at the other positions. The minimum over all choices is three. With seven bits it is two. At eight bits a shift of 32 repeats the direction. At each window remove the common power of two in its integer gain by majority among the four valuations. At least three entries have that valuation even with one arbitrary replacement. Vote for the remaining odd multiplier and accept only a unique shift with three agreeing entries. This procedure needs the valuation and eight bits **after** removing that factor.

## Measurements

On the ordinary prepared Level 5 experiment with pilot 14130228, the even streams again gave all 876 eligible bearings from the [nineteen stations](rings.py) and ninety releases. The unmodified phase reader refused all 876 late windows. The new reader recovered the predicted $2n-2$ paired advances on all 876 before and after corrupting one late sum, with independent gains. It also read all 9,636 comparisons at shifts 1 through 11. Widening the search through shift 43 made all 876 clean late comparisons ambiguous. These are repeated measurements on the same releases.

On unprepared [openings](residue.json) 14130230 and 14130231 at each of Levels 0 through 4, every one of 13,640 home records predicted the eighteen remaining odd residues through triple 43. At fixed gain all 6,854 records starting odd gave the right shift in all fifteen damaged comparisons per home. Of the 101,790 comparisons starting even, 1,725 were ambiguous. None excluded the right answer. The first four sums here come from a known position relative to launch. [A longer reader](GAP.md) removes that requirement and covers even sums too.

Run `python -m model.candidate_laws.hinge.packet_clock.residue_trial` with assertions enabled. [Digests](residue.json) use [arrival order](BEARINGS.md#replay) before any damage. The unprepared digest at each level takes both openings in order. Seed 14130229 controls gains and damage in the prepared test and 14130232 controls the unprepared errors. The test damages a copy after delivery. It supplies no protection against a missing send in a running repair, no restored unit fringe and no proper duration per packet.
