# Why a pair clock does not require one return frequency

**The two product words can give the same clock readings for every
integer wait and different answers after three echoes.** The difference
is measurable when the apparatus brings the blank back into the next
cycle. On the registered bridge a probe starting on one product order
has a single frequency. The opposite order and the blank both fail that
test.

[Location test and notation](README.md) · [Exact checks and controls](test_clock_echo.py)
· [Background offsets](OFFSET.md)

## Which event starts the clock?

Use the [Level 3 comparison](README.md#what-the-pair-reads) of 726 and
1049. Keep the two coins coherent, count continuing records under c3
and c6 and use fresh copies at each setting. These are calculated
comparisons on the archived contact. Write $B$ for blank, $A,L$ for
the orders with labels 4 and 5 respectively at 726,
$\beta=(A-L)/\sqrt2$ for the birth and $\gamma=(A+L)/\sqrt2$.

The [record-clock proposition](../../../../../../paper/observers_are_all_you_need.tex#L603)
calibrates a phase gate on a **chosen two-level code**.
[StrictBirthReaders](../../../../../../Lean/EventAlgebra/StrictBirthReaders.lean#L32)
uses the two written orders. A held pair can follow a two-level phase
law for any relative phase. The [spatial hand](../../../CLOCKS.md) uses
two modes of a cell. Neither construction asserts that repeating a
coherent inverse with the blank accessible gives a two-level clock.

Indeed for the cycle $U=J_s\operatorname{diag}(1,a,b)$ with $s=\pm1$,
$$
 UB=\beta,\qquad U^2 B=(a+b)B/2+s(a-b)\gamma/2 .
$$
Thus the blank and birth span an invariant pair precisely when $a=b$.
Equal shares satisfy this on the quadratic bridge. The registered
charges at vacancy give $a=1$, $b=e^{-i/12}$ and require all three
directions.

For each starting word $j$ let $p_n=1-|\langle j,U^n j\rangle|^2$
and $R_j=p_1p_3-(p_2-p_1)^2$. The [matrix test](test_clock_echo.py)
gives $R_B=\tfrac12\sin^2(\arg(a/b))$ and interchanges $a,b$ in
[the formula for $R_L$](README.md#a-test-using-locations-alone) to
obtain $R_A$. At vacancy the registered residuals in order $B,A,L$
are approximately 0.00346419, 0.00259814 and exactly zero.
Requiring both ordered probes to give one line with $p_2<3/4$
would force $a=b=1$, hence $p_2=0$ for both. The recorded second
probability at vacancy is 0.0013013299873.

The [electric locality proposition](../../../../../../paper/executable_observer_construction.tex#L2480)
leaves the bridge factor free because its row of the face boundary
vanishes. The [declared c4 choice](../../../SPEC.md#declared-construction)
takes the same square law on every edge. The paper's subsequent
reader law uses a zero shift and one full shift as inputs. Joint
Gauss conservation also holds with real responses $u,v$ summing to
the parent $d$. On the vacancy side an incoming stock response $y$
adds $y$ to both the stock reading and the outward flux. Preservation
of this difference places no further restriction on $y$.

## A control with the same two-word phase

Use a vacancy at 727 and a spectator of response $x$ at 732. Balance
the opening with no visitor active. For this control put a double
at 1049, colours at 1051 and 1054 and vacancies elsewhere except as
listed below. Both other neighbours of the double are occupied, so
726–1049 is the only strict opening.

| Spectator | Further stocks on the large side |
|---|---|
| Vacancy | Colour at 721 |
| Colour | None |
| Label 5 | Colours at 721, 724, 1042 and 1043, label 4 at 1048 |

All totals vanish for $d=-3$, colour $+1$ and $u+v=d$, even with
opposite signs. These are supplied control placements. Use the
stationary opening with no offset. Put $g=1/108$ and
$$
 a_x=e^{-ig(u^2+2xu)},\quad b_x=e^{-ig(v^2+2xv)},\qquad
 r_x=b_x/a_x=e^{-ig(d-2u)(d+2x)} .
$$

On the fresh birth wait $n$ records without an intervening echo.
At the end count blank after the echo. On separate copies multiply
$L$ by $-i$ just before that echo. For the two blank rates $X,Y$,
$(2X-1)+i(2Y-1)=r_x^n$. This test uses a single terminal echo.
It is a prediction on prepared copies, separate from the location
counts in the bank.

Change $(u,v)$ from $(0,-3)$ to $(108\pi,-3-108\pi)$, keeping
the gain. For integer $x$, both factors $a_x,b_x$ acquire the
same multiplier $e^{-108\pi^2 i}$, by direct expansion. Thus all
two-word clock comparisons agree at vacancy and colour, even for
arbitrary programs confined to those two words until the terminal
read. The common multiplier has no effect on their density matrix.
With the blank reused each cycle, $R_L$ changes from zero to
**0.58598505** and **0.56843801** respectively. The control uses
real-valued shifts outside the released integer table. A direct
flux read also separates it.

## A second material source can break this ambiguity

Use the label-5 spectator in place of the colour, so $x=v$ follows
the same product response. For a fixed split, suppose the observers
measure the two complex equalities
$$
 r_0=e^{-igd^2},\qquad r_v=r_0^3.
$$
The first needs a calibrated full-parent phase. The second tests the
change of the relative rate with a copy of the product present.
They imply integers $m=gdu/\pi$ and $n=gu(d-2u)/\pi$.
If $u\ne0$ and $g>0$, then
$gd^2/\pi=2m^2/(m-n)$ is rational. Thus an irrational calibrated
$gd^2/\pi$ forces $u=0$ for all real splits. At the stated gain the
registered second phase is $e^{-i/4}$. The signed control above misses
it by a nonintegral number of turns.

Without a parent calibration even the three relative phases at
vacancy, colour and label 5 can agree. Take
$T=1/12+6\pi$, $u=-3\pi/T$, $v=-3-u$ and
$g=T^2/[9(T-2\pi)]$. The three negative phase arguments in the
exponent, written as positive costs, differ from $1/12,1/36,1/4$
by exactly 3, 1 and 8 turns. The parent cost $9g$ misses its target.

These exact implications use a fixed phase convention, common gain
and the same source identity across preparations. Finite readings
cannot establish an irrational phase or exact equality. The
registered charge assignment supplies the phases used here.
Neither clock construction requires the two equalities or the
single frequency of the ordered probe.

Run from the research repository.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/bridge_line
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider "$p/test_clock_echo.py"
~~~
