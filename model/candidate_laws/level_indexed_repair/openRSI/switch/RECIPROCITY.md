# Can D keep the same calibration in both directions?

**2a and 2b · OW-26.** In the [four-reader experiment][four], U, B and W can now check the response attributed to D with a path measured in the other direction. At the reference, **both numbered exits at D separately give 1, 3 and 8 matches per 55 entrances**, exactly the three reverse counts. If that reciprocity persists to first order with the calibration fixed, D’s return frequency must fall as the shape ratio $a$ increases. A [shared entropy gain][conditional] for the two specified sections would require a rise.

This measures reciprocal counts on 24 archived tours. The derivative tests are conditional. The archive gives no continuous variation. See also [which four points fit in three dimensions](GROUND.md).

## The measurement

Use the Level 2 and bounded Level 202 openings with 5,400 extra units at T. A registers entrances 82–136 and 137–191 on its receipts from P. Use the last issue of each reader before each such entrance, with the preceding trip cleared. Match the four records by the registered tour and entrance. D touches W. The path order is U–B–W–D, with A and C taking the U,W roles in either order. Use A's exit back to P and the first numbered collector exits at B and C as the three selected exits $u,b,w$.

Follow last issues from one reader until a path exits. Define $F_i$ as the frequency of a path from D ending at the selected exit of $i$. Define $R_i$ as **half** the frequency of a path from $i$ ending at either exit of D. The [replay](reciprocity.py) also separates the two outlets before pooling. Let $p$ be the fraction with D paying W directly. Write $Q$ for half the frequency with all three selected exits and either D exit used directly.

| Reading per 55 | U | B | W |
|---|---:|---:|---:|
| From D to the selected exit | 1 | 3 | 8 |
| To D's first exit | 1 | 3 | 8 |
| To D's second exit | 1 | 3 | 8 |

Every tour gives $55p=13$ and $55Q=1$. These are retrospective comparisons. Which part of D's record W can know before announcing its own result is a separate question.

## Which frequencies force the derivative?

Use the [exterior family][ends]. Keep completions of each exterior pattern equally weighted. Let $X$ indicate U's spare exit and $Z$ indicate W paid D. Keep the frequency $\Delta$ of using $u,b,w$ together fixed at $3/55$. Take $a=P(b,w)/\Delta$, $c=P(u,b)/\Delta$ with $(3a-1)(3c-1)=56$. Then $a=3$, $c=8/3$ and $c'=-7/8$ at the reference, with derivatives per unit $a$. Write $v=a-2$, $z=c-2$. The four sums of exterior weights in order $00,10,01,11$ can be normalized to $3(1,v,z,vz)$ with total weight 55 after counting completions.

Among patterns with $Z=0$, let $t_x$ be the share of weight on D paying W at $X=x$. At the reference both shares are $1/3$. For the D return pattern the three path counts among its completions are
$$
 B_0=(1,2,5),\qquad B_1=(0,1,3).
$$
They follow by enumerating eight and five completions. For $Z=1$ each D exit gives exactly the same respective vectors in the reverse direction among five and three completions. Thus
$$
 F=\Delta(t_0 B_0+v t_1 B_1),\qquad
 R=\Delta\,\frac z2(B_0+v B_1),\qquad
 p=\Delta(8t_0+5v t_1),\qquad 2Q=\Delta(1-t_0).
$$
In particular $3p=5F_W-F_U$ and $F_U+2Q=\Delta$ without any reciprocity assumption.

**One common conversion.** Test $K F_i=R_i$ for $i=U,B,W$, with $K=1$ at the reference. Any two of the three equations force $t_0=t_1=t=z/(2K)$ locally by the two independent columns. If the equations are checked only to first order the same implication holds to that order. Consequently
$$
 p=\Delta(5a-2)t,\qquad
 \boxed{55p'=5-26(55Q')=-193/16-13K'.}
$$
A fourth joint frequency thus checks the derivative without supplying a rate of change for the calibration. One comparison alone leaves one linear combination of the two shares free, and none of the three alone fixes $p'$.

## How far must reciprocity fail?

Take the three-door entropy at U and the additional information $H(W\mid D)$ after D reports. The [conditional entropy calculation][conditional] gives the required value for one common positive area gain,
$$
 L=55p'=6\frac{\log(8/5)}{\log(21/13)}-\frac{21}4\frac{21\sqrt2}{32}
 \ \in (1.0078677,1.0078678).
$$
Exact reciprocity then requires $K'=-(L+193/16)/13$ and $55Q'=(5-L)/26$. Fixed $K$ predicts $55p'=-193/16$. The sign conflict holds even for unrestricted real derivatives.

There is a sharp resolution test. For an independently specified slope $h=K'$, set $r_i=55(K F_i-R_i)'$ at the reference. If the entropy gain is common then
$$
 \max_i |r_i| \ \ge\ \frac{|L+193/16+13h|}{2}.
$$
At fixed conversion at least one of U and W must exceed **6.535** in this normalization. Indeed $3(L+193/16+13h)=5r_W-r_U$. To see sharpness, call the quantity inside the absolute value $\delta$. Relative to the reciprocal solution change $3t_0',3t_1'$ by $-\delta/2,\delta$. The two vectors above give residuals $(-\delta/2,0,\delta/2)$, with the required $p'$. All sufficiently small displacements allow these slopes since the starting shares are interior. No choice of the split between D's two numbered exits affects this test.

**Controls.** The [earlier redistribution][conditional] within class 00 changes $p'$ with no change in the three-reader geometry. It changes a path response. Conversely increasing the weight of D's first exit in class 01 and decreasing the second equally changes their W counts at rates $+5,-5$ per unit weight in 55. The pooled comparison and $p$ both stay fixed. Equal counts of the individual outlets at the reference do not prove equal slopes.

Use `python3 -IBS reciprocity.py` here. The replay checks the coefficient identities one exterior pattern at a time, two finite changes of shape on either side of the reference, both attachments of D, and the sharpness directions. All weights beyond the census describe comparison curves. Testing them physically requires an operation on the same aperture preserving the stated completion and volume identities. The proper area, entropy assignment and relation to a gravitational reading remain open.

[four]: ../../experiments/tidal_shape/reply_area/four/README.md
[ends]: ../../experiments/tidal_shape/reply_area/endpoints/README.md
[conditional]: ../community/CONDITIONAL.md
