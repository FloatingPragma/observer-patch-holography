# How much does a near match of the two rim averages imply?

Use the [echo reconstruction](rim_echo.md) on \(u=1/4,\ v=1/2\). Let \(G=M_2-M_1\). Under the two exact local entropy signs, the sharp bounds on the middle third \(1/3\le r\le5/12\) are
\[
 M_1-8G\ \le m(r)\le\ M_1+12G,\qquad
 M_1-189G\ \le \overline D\le\ M_1+\tfrac{375}2 G .
\]
Here \(\overline D\) averages the inward coefficient \(D=-r^2\delta\ddot r\) uniformly in **areal radius** over that third. The second bound applies to this mean only.

If the readings establish \(M_1\ge T-e,\ M_2\le T+e\), including source and calibration errors relative to the target T, then \(0\le G\le 2e\). Use \(M_1=M_2-G\) in the upper bounds. Thus \(T-17e\le m\le T+23e\) and \(T-379e\le\overline D\le T+374e\). In particular \(e<T/379\) forces a positive mean. A resolved negative gap would reject the joint premises.

## Where the constants come from

Write \(L=v-u,\ x=(r-u)/L,\ y=1-x,\ C=25/9\). The two signs give \(m'\ge0,\ Q=D-m+Crm'\ge0\). Use
\[
 w=6xy/L,\quad\lambda=Lxy/(4Cr),\quad
 M_1=\int 2yw m\,dr,\qquad M_2=\int w[m+\lambda(D-m)]\,dr .
\]
Put \(k=3x^2y^2/2\). Then \(Crw\lambda=k,\ 2k'=(1-2x)w\) with derivative in r. Integrating by parts gives
\[
 G=\int k\,dm+\int{k\over Cr}Q\,dr.
\]
The cumulative weight of \(M_1\) is \(H=x^2(1+2y+3y^2)\), with \(1-H=y^3(1+3x)\). At a fixed interior radius s,
\[
 m(s)-M_1=\int_{r<s} H\,dm-\int_{r>s}(1-H)\,dm .
\]
Now \(H/k=2+4/(3y)+2/(3y^2)\) increases to 12 at the right edge of the middle third. The ratio \((1-H)/k=-2+4/(3x)+2/(3x^2)\) decreases to 8 at its left edge. This proves the first bounds.

Let h be \(3/L\) on the middle third and zero outside. Its cumulative weight B equals \(3x-1\) clipped to [0,1]. Then
\[
 \overline D-M_1=\int(H-B-Crh)\,dm+\int h Q\,dr .
\]
Outside the third the first coefficient divided by k lies between −3/2 and 11/2. Inside, \(dH/dx\le16/9<3\) so \(B-H\le1/9\). Also \(Crh>1,\ k\ge2/27\) and \(Crh\le5C\). The first ratio lies between −189 and zero, and \(Crh/k\le375/2\). This proves the second bounds.

## Sharpness and limits

Concentrate \(dm\) inside the third against its left edge for the lower m limit or its right edge for the upper m and lower release limits. Set Q to zero. For the upper release limit put all the gap in Q against the right edge. These approach each extremal ratio independently. A Q pulse narrowing at the midpoint instead gives arbitrarily large pointwise D at fixed positive gap. A constant shift of m and D together adjusts the two means equally.

The [exact test](test_rim_error.py) integrates polynomial pulses with rational arithmetic. Smooth bumps give the same limiting ratios. Sharpness uses only these two inequalities and the two averages. Additional regularity bounds or restrictions on physically admissible source responses can narrow the range. No signs or echo precision on the actual compact source are assumed established.
