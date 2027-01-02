# Five late transfers on a matched pair of intervals

Use the free observers, stable proper clock units and fixed directional registration waits of [the oblique inverse](OBLIQUE.md). Assume $b>0$, $\ell>0$ and $z\ne0$. Use the same early measurements of $E_F,E_R$. Three late forward and two late reverse transfers suffice **if the two reverse readings reproduce a forward interval on both clocks**. Four forward and one reverse can leave even $b$ ambiguous. With [unmatched intervals](OTHER5.md), three forward and two reverse can also fail even if both observers know the sign of $z$.

## A match the observers can verify

Write $x$ for the sender's reading and $y$ for the receiver's registration, in the common units. Let
$$
 u=x+y,\quad v=y-x,\quad r=C+D,\quad q=D-C,\quad
 t=\frac{\gamma-1}{\gamma+1},\quad H=2|h|.
$$
Apply the same definitions separately in each direction. The late conic gives
$$
 (v-q)^2=t(u-r)^2+H^2,\qquad v>q,\quad u<r.
$$
Indeed $2p^2/(\gamma+1)=4h^2$. The negative-time flight conditions must still be checked on the recovered readings. The graph $v-q=\sqrt{t(u-r)^2+H^2}$ is strictly decreasing and strictly convex on this branch.

Order the forward points by increasing $u$. Require the reverse points to give the same $\Delta x,\Delta y$ as forward points 1 and 2. Thus $\Delta u,\Delta v$ agree too. For fixed $\Delta u>0$, the increment of a strictly convex graph increases strictly with the starting argument. So both intervals have the same centered endpoints. In particular $q_F-q_R=v_{F1}-v_{R1}$. Since $E_F-q_F=L-(\gamma-1)h$ and $E_R-q_R=L+(\gamma-1)h$, we know
$$
 J=\frac{v_{F1}-v_{R1}-E_F+E_R}{2}=(\gamma-1)h.
$$

Now use just the forward points, dropping the subscript $F$. Set
$$
 s=(u_2-u_1)/2,\qquad a=(v_1-v_2)/(2s),\qquad
 c=(v_2-v_3)/(u_3-u_2).
$$
Thus $0<c<a<\sqrt t$. Put $X=r-(u_1+u_2)/2$, $Y=(v_1+v_2)/2-q$. Subtract the conic equations across the first and second intervals to get
$$
 tX=aY,\qquad
 Y(t)=\frac{(u_3-u_1)t-c(v_1-v_3)}{2(a-c)} .
$$
Adding the first two conic equations now gives
$$
 (t-a^2)(Y^2/t-s^2)=H^2=J^2(1-t)^2/t^2 .
$$
On $a^2<t<1$, $aY>ts$, the left side has derivative
$$
 X^2-s^2+2(t-a^2)YY'/t>0.
$$
These restrictions form an interval since $Y$ is affine, and every physical solution satisfies them. The right side decreases strictly. Thus there is at most one physical root.

Recover $r_F,q_F$ from $X,Y$, and $r_R,q_R$ by translation of the matched endpoints. Recover $C,D$ from their sum and difference. Then $\gamma=(1+t)/(1-t)$, $h=J/(\gamma-1)$, $z=(\gamma+1)h$, $L=E_F-q_F+J$, $\ell^2=L^2-z^2$, $b=\sqrt{2(\gamma-1)}/\ell$. The waits are $d_F=D_F-C_R$, $d_R=D_R-C_F$. Check both early equations, the conics, nonnegative waits and the physical windows. This is a sufficient condition on the readings. Arranging the exact match may itself take more trials.

## Why four plus one can miss the slope

Take $E_F=100$, $E_R=207/2$. Use these late readings
$$
 (x_F,y_F)=(-2n+1/n,-n+2/n),\qquad n=9,8,7,6,
 \qquad (x_R,y_R)=(-10,-2).
$$
Both solutions have $\gamma=5/4$, $C_F=D_F=0$, $p^2=9/2$. In each row take $z=9h/4$, $L=100+h/4$.

| $h$ | $L$ | $b^2$ | $K$ | $V$ |
|---:|---:|---:|---:|---:|
| $1$ | $401/4$ | $1/20090$ | $5$ | $3\sqrt{21}$ |
| $-1$ | $399/4$ | $1/19890$ | $4$ | $6\sqrt3$ |

For the reverse transfer take $C_R=-10+(V+K)/2$ and $D_R=-2+(V-K)/2$. Then $u-r_R=-V$, $v-q_R=K$, and $K^2=4+V^2/9$. The waits $-C_R,D_R$ are strictly positive. The early B minus A clock offset is $C_R-h/4$, giving the same two early differences. All late emissions, physical arrivals and registrations have $-20<W<0$ in both rows. For example each row permits a profile $F=1$ before $u_{\rm wave}=0$, $F=1+b u_{\rm wave}^2/2$ up to $u_{\rm wave}=1$, then the tangent line. Its linear tail starts before $W=-100$. Early sends can be chosen sufficiently far before the pulse in both descriptions.

[Exact replay](match5.py) checks both rows and a matched example with $n=8,7,6$ and reverse points shifted by $(-1,2)$ from the first two. Run `python3 -IBS match5.py`. These are synthetic proper-clock readings.
