# Removing the interval match can change the inferred slope

Keep the assumptions and notation of [the matched comparison](MATCH5.md). Even knowing the sign of $z$ need not rescue three forward and two reverse readings if the intervals are unmatched.

Use $E_F=401/4$, $E_R=405/4$. Write $P_n=(-2n+1/n,-n+2/n)$. The three forward readings are $P_9,P_8,P_7$. The two reverse readings are $P_{10}+(-1,1/2)$ and $P_5+(-1,1/2)$.

**First solution.** Take $t=1/9$, $h=-1$, $L=100$, $C_F=D_F=0$, $C_R=-1$, $D_R=1/2$. Then $\gamma=5/4$, $z=-9/4$ and $b^2=(1/2)/(100^2-81/16)<1/19900$. Both waits are positive.

**Second solution.** Vary $t$ continuously from $0.10916$ to $0.10917$. Use the three forward readings to compute $Y(t)$ and $H(t)>0$ by the left side of the matched calculation. Take $h=-H/2$ and recover $q_F,r_F$ as there. For the actual shifted reverse points in $(u,v)$ coordinates, put $d=\Delta u/2$, $g=-\Delta v/\Delta u$. Their means give
$$
 Y_R=\sqrt{t\left(d^2+\frac{H^2}{t-g^2}\right)},\qquad
 q_R=\bar v_R-Y_R,\qquad r_R=\bar u_R+gY_R/t.
$$
These expressions impose both reverse conics by addition and subtraction. The early readings now require
$$
 B(t)=q_F-q_R+1+\frac{2tH}{1-t}=0.
$$
The [rational enclosure check](other5.py) gives $B(0.10916)>0.0002$ and $B(0.10917)<-0.0002$. All denominators and radicands stay positive on the whole interval. Therefore a root exists. Set $L=E_F-q_F-tH/(1-t)$ and recover the other parameters as in MATCH5. The early clock offset at B relative to A is $C_R-C_F-(\gamma-1)h$.

The same interval check gives $97<L<98$, $|z|<2$, $1/19900<b^2<1/10000$ at a root. Both waits are positive and both directions satisfy $u<r$ and $v>q$. Thus $v-q>2|h|$ gives a future arrival. The physical emissions and registrations bound each arrival between them, with $-30<W<0$ throughout. The profile example of MATCH5 places these events in the tail. Both solutions have negative $z$ and give the same five readings, with different slopes.

Run `python3 -IBS other5.py`. The checks use rational arithmetic and bound square roots by consecutive multiples of $10^{-12}$ via integer square root. The readings are synthetic.
