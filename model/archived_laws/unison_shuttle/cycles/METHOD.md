# Work estimates under feedback

**Which readings can be held out?** In [Shuttle](../law.py)
the close $C_t$ can select the next contact order and hence
the trips. Exclude every nonterminal close. Conditional on
the preparation, opening differences and nonterminal close
errors, the paths, stop $T$ and central electric means are
fixed. The [turns](../../unison_loom/law.py) use only opening
differences. Under the declared independent Gaussian errors,
each opening mean is independent of that difference. Rate
errors affect neither ordering nor motion. The final consent
uses only loads, so the last close is also available.

Write $E_t$ for the central electric mean after active write
$t$, with the quiet initialization $E_0=0$. Measure it by
$Y_t=(lo_{t+1}+hi_{t+1})/2$ for $t<T$ and $Y_T=C_T$.
Each error has variance 3. The independent corner reading
$Z=(2\Im A-3\Im B)/5$ has variance $39/25$ about its mean
$z$. For oriented edge by corner incidence $C$ and ring lengths
$m$, set $B=C\,\mathrm{diag}(2/m)$ and $K_t=Bz_t$.
The [central balance](../../unison_loom/BALANCE.md) gives

$$
E_t-E_{t-1}=f_t-K_t ,
$$

where $f_t$ is **every** recorded lower-home gain, including
the strict repairs. Use the signed subset $F_t$ of those gains
on selected moves and zero elsewhere. Let $n=\sum F^2$.
All norms and pairings below sum over the entire settlement.

## 2a · Two prices and two instruments

The [action](../../unison_loom/ACTION.md#work-and-stability)
gives

$$
W_f=n/12+\sum_t F_t\cdot E_{t-1}/6,\qquad
W_m=\sum_t F_t\cdot(E_{t-1}+E_t)/12.
$$

The direct electric estimates substitute $Y$ for $E$ and
$Y_0=0$. The weights $w_t$ on $Y_t$ are $F_{t+1}/6$ and
$(F_t+F_{t+1})/12$, setting $F_{T+1}=0$. The variance is
$3\|w\|^2$. Adding weights before squaring accounts for
repeated uses of a meter.

Independent of these estimates, loops measure the difference
$W_f-W_m=\langle F,K\rangle/12$ using $BZ$. A two-move
return with gain $s$ on a seam at $t$ and $-s$ at $u$ has
no intervening gain on that seam. Telescoping the balance
gives $W_f=s\sum_{j=t}^{u-1}K_j/6$ on that seam. Subtract
$s(K_t-K_u)/12$ for midpoint. The loop variance is $39/25$
times the squared norm of the total weights on $Z$. Add the
independent variances when checking a difference.

## Combining the same readings

Let $A$ denote the backward difference in time with zero
initial value. For either price replace the linear term
$\langle w,E\rangle$ by

$$
\langle w-A^T\eta,Y\rangle+\langle\eta,f-BZ\rangle .
$$

Every coefficient $\eta$ fixed by the conditioning above gives
the same expectation. Minimize the conditional variance
$3\|w-A^T\eta\|^2+(39/25)\|B^T\eta\|^2$. The normal
equation is

$$
AA^T\eta+(13/25)BB^T\eta=Aw ,
$$

where $A$ acts in time and $B$ acts in space. The
[reader](prices.py) diagonalizes the spatial term and solves
one tridiagonal system per nonzero mode. On its kernel use
$A^T\eta=w$. This combination relies on the given balance
and noise model. Its precision excludes calibration error and
variation in the actual work between spheres. Five standard
errors is an exploratory threshold for each comparison.

## 2b · Separating the gradient

On the sphere, $B$ spans all edge circulations. For charge
incidence $D$, $DB=0$ and the ranks 319 and 161 sum to 480
on L2. Let $P$ project orthogonally onto gradients, the
kernel of $B^T$. Balance gives $PE_t=P\sum_{j\le t}f_j$.
Project both $F$ and the electric signal before evaluating
work, including the projected self cost $\|PF\|^2/12$ in
the first convention. Both prices then have the same gradient
contribution

$$
G=\sum_t PF_t\cdot P\left(2\sum_{j<t} f_j+f_t\right)/12.
$$

For all transfers this telescopes to $\|P\sum f_t\|^2/12$.
For a closed panel $D\sum F_t=0$, so inserting $F$ instead
of $f$ gives zero. Only the cross term from other transfers
contributes to $G$. Subtracting $G$ from the total leaves the
circulating contribution with unchanged detector variance.
This split uses the assigned edge inner product. It cannot
tell which physical process paid for that work.
