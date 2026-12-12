# Three beats, one electrical shift and a missing direction

**Two disjoint pairs can keep one comparison running through an entire wait.** A transfer at the opening adds exactly $-1/108$ radians per paired record to their joint rotation. Going the long way around both rims changes the oscillating part but preserves the rate. One stationary component begins to turn. The records exclude a common rescaling of elapsed time as the sole explanation.

A signed mark on either rim appears in **that same clock signal**. The response distinguishes the two isolated marks but loses their sum. Even granting both receivers every wait on both routes, this reading cannot recover two independent amplitudes.

[Design](DESIGN.md) · [Replay](read.py) · [Clock probabilities](readings.json) · [Unsorted comparison](window.py) · [Four-path simulation](test_rate.py) · [Finite identities](Rate.lean)

With [a freely turning hand at each receiver](interval/NOTE.md), the different raw rates follow from the numbers of electrodes. Both calibrated rates stay equal during the changed signal.

A [directional test](bearing/NOTE.md) predicts opposite signs at the same count. Removing the local charge response removes both turns.

## Who reads it?

Use [the late comparison](../survey/late/NOTE.md) on 77348–77458, release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1360240000 to short labels. These are simulated follow-ups. Use active copies of the same L, M, H preparations and both [reference choices](../../../../row_26/catalogue_source/stress/total/retained/NOTE.md). This new detector disturbs the fields on its clock copies.

* Service of 1572 → 1575 writes $3u$ on tap 6, with $u=0,1$ equally likely. Ordinary parking has $u=0$. On the retained parked reference the booked tours may add a circulation. Keep all openings, flags, tickets and outputs. The resolved readings use a retained flag or a separate final order comparison. The pooled test ignores those labels.
* Pair 0, 1234 → 1569, and pair 7, 1573 → 1594, each split once after launch. Only the field runs until the terminal analysers. Never copy an intermediate clock order. Both pairs compare local c6 counts with the supplied c3 correspondence. Each chosen wait needs fresh preparations and continuing records.
* Use the [two-axis order readers](../../../../row_28/record_ball/capacitor/tick/README.md). With initial order $Z=+1$, dressed exchange $X$ and $Y=iXZ$, split by $(I-iY)/\sqrt2$. Use the two local exchanges directly. For a control conjugate each far exchange by the four approach swaps and their inverse, with the field parked during the word. The [listed paths](readings.json) restore every intermediate label. The long route at 7 crosses the opening. The short route uses neither source endpoint.
* The initial exchange write at 0 is $s=+1,-1,+1$ on L, M, H respectively. The other exchange writes $-1$. Use this local orientation to form $G_n=\langle(X_0+i sY_0)(X_7+iY_7)\rangle$. Choose $XX$ or $-sYY$ equiprobably for the real bank, $XY$ or $sYX$ for the imaginary bank. Multiply the signed outcomes. The positive fractions are $1/2+\Re G_n/4$ and $1/2+\Im G_n/4$. This measures joint parity.

## One compact oscillation

Let $C_i$ be the signed rim columns, $L=C_0-C_1$, $v=e_0-e_7$ and $d=v-L/6$. The [contact check](../survey/late/read.py) gives $Kv=L$, $KL=6L$ for $K=CA^{-1}C^\top$. Thus $C^\top d=0$, $\|d\|^2=5/3$, $d_6=1/6$, $\|L\|^2=12$ and $L_6=-1$.

Number the order bits by 0 and 7. On L and H the parity compares early 11 against 00. On M it compares 01 against 10. The difference of the two electric translations is always
$$
 d+rL/6,\qquad r=1\ \text{direct},\quad r=-5\ \text{detour}.
$$
On M the two individual shifts have equal squared projections on each eigenspace. Their sum is orthogonal to both components of their difference. Thus the difference of self energies vanishes. On L and H the two squared contributions are $5/3$ stationary and $r^2/3$ oscillatory.

Use the [c4 phases](../../../../row_26/catalogue_source/opening/PHASE.md) and [c5 visibility](../../../../row_02/dressed_charge/ECHO.md) with no extra arm phases. The incident electric shift enters through its cross term with the difference. The displacement difference alone sets visibility. All other free modes drop out. Set $\cos\theta=2/3$ and $S_n=\sin(n\theta)/\sin\theta$. For an added circulation let $l$ be its dot product with $L/6$. On the retained reference, 34 of 408 tickets give $l=-3$, the rest $l=0$. Then
$$
 G_n=\exp\left[-\frac{r^2(1-\cos n\theta)}{108\sqrt5}\right]e^{i\phi_n},\quad
 \phi_n=-\frac{(b+u)n+[a r^2+r(2l-u)]S_n}{108}.
$$

Here $a=1/3,0,1/3$ respectively. With $z=E_0-E_7$ in the stationary preparation, $b=2z+5a$. The opening adds $6u d_6=u$ to the stationary term and $urL_6=-ur$ to the moving one. The compact mode displacement energy divided by its frequency is $(r^2/3)/(36\sqrt5)$. The visibility exceeds 0.81 on both routes. Copying either intermediate order erases the comparison.

## A rate and a held prediction

On each labelled class measure the phases at waits one and two. Since $S_1=1,S_2=4/3$, the carrier rate and later phases follow
$$
 \omega=(3\phi_2-4\phi_1)/2,\qquad
 \phi_n=n\omega+S_n(\phi_1-\omega).
$$
The replay checks the first twelve waits within one radian and predicts waits three through twelve from the first two rounded banks. Error $e$ per input phase costs at most $7e/2$ in the rate. Subtract fixed path phases using zero delay.

| Preparation | $z$ | No transfer, $324\omega$ | Transfer, $324\omega$ |
|---|---:|---:|---:|
| L | −7/6 | 2 | −1 |
| M | 0 | 0 | −3 |
| H | −5/6 | 0 | −3 |

The transfer minus no-transfer phases without added loops are $-(n-S_n)/108$ and $-(n+5S_n)/108$ on direct and long routes. Five times the first plus the second, divided by six, is exactly $-n/108$. This recovery requires no knowledge of the oscillation period. Neither a fixed phase offset nor a common clock multiplier explains the data.

## Are all three frequencies visible together?

Pool the direct parity results without reading the source flag, ticket or voltage label. Keep the local sign convention. Choose service with joint weight $1/6+t x_i$ and reference with $1/6-t x_i$, where $x=(-1,0,1)$ and $t=-1/20,0,+1/20$. Measure the complex mean before forming any phase.

Without bounded modulation the coefficients on $\exp(ik n/324)$ would be

| $k$ | −3 | −1 | 0 | 2 |
|---|---:|---:|---:|---:|
| Weight | $1/6+t/2$ | $1/12-t/2$ | $1/2-t/2$ | $1/4+t/2$ |

Over $N=2036$ waits from zero, project the actual mean onto each exponential and divide by $N$. Each projection differs from its weight by **less than 0.018** on either reference. Write $q=1/(108\sqrt5)$. Loss in visibility is at most $2q$. The mean absolute modulation coefficient is bounded by $\mathbb E(a+u+2|l|)\le2/9+1/4+1/4=13/18$. Since $|S_n|\le3/\sqrt5$, total complex displacement costs at most $25q/6$. Leakage from other ideal carriers costs less than 0.0002 by the geometric sum bound $\pi |N-648\pi|/(2N)$ for these nonzero differences. A uniform additional complex error below 0.006 per wait still separates the extreme settings on each line. No such sample precision is claimed.

The [three-beat cell comparison](../../../../row_28/record_ball/recovery/clock/README.md) asks for one hand carrying three specific modular transitions. Here the magnitudes in ratio 1, 2, 3 come from different charged histories in a pooled parity spectrum. No single preparation in the table supplies all three transitions. Changing $t$ redistributes their strength while their rates stay fixed.

## What arrives from each direction?

On separate copies inject signed counts $m,k$ of the [two unit rim words](../survey/late/readings.json) at launch. They restore the stocks. These marks on the same rims shift $l$ by $m-k$. At every wait on either route
$$
 G_n(m,k)=G_n(0,0)\exp[-i r(m-k)S_n/54].
$$
This survives pooling since the multiplier is common to every history. At one the direct rotations for isolated positive marks are $-1/54,+1/54$. Their sum is invisible at every wait even though the local electric readers see it. Measuring both paths changes the sensitivity by a factor of $-5$ and leaves the response rank one. This detector cannot recover a second independent bearing coordinate. The result supplies no correspondence to the [local colour sky](../../../../row_28/record_ball/recovery/ports/README.md), proper time or a gravitational shift.

The independent tests construct all four field histories on a finite extension and evaluate both parity banks. Run from RER with the adjacent Collider. Omit the full switch for the pinned sample.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Rate.lean")
~~~

[Three equal charged encounters](contact/NOTE.md) test a different source on the same contacts. They resolve an outgoing change after subtracting free flight.
