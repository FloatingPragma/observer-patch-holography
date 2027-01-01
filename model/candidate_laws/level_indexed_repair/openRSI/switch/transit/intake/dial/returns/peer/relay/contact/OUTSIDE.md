# Can another pair of observers count the two paths?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** No fixed nonnegative weight per directed receipt reproduces the ratio of the two [longest payment paths](README.md#what-the-path-length-measures) across the load controls. This holds separately at 170 and 131, even if each uses its own weights. It includes any outside pair, any mixture of pairs and even contacts involving 170 or 131.

The distinction between counting and subtracting matters. A signed combination on seven outside directions gets the right two advances on **all 2,904 purchases**. It runs backwards between two intermediate pulses.

## The reading

Start at the [purchase after 18’s credit 57](../PULSES.md#three-payments-before-the-return). Use pulses 2, 3 and 8 from 135 at 170, or pulses 1, 2 and 6 from 170 at 131. For each stop take the prefixes of signed books [reaching that receipt](../pendulum/README.md#what-to-read). Each receipt in those prefixes counts once, even if its report reached the observer on several routes.

For purchase $s$ and ordered contact $e$ let $x_{se}$ and $y_{se}$ count the additional receipts from first stop to middle and from middle to last. Assign weights $w_e\ge 0$ fixed across purchases. The two advances are $X_s=\sum_e w_e x_{se}$ and $Y_s=\sum_e w_e y_{se}$. Require $X_s>0$. Origins and a positive rescaling per trial cancel from $Y_s/X_s$.

The path counts are 6 followed by 24 or 26. Write the second as $2n_s$. Even on the [eight-buyer menu](README.md#changing-one-grant) alone, **at least one absolute error in $Y_s/X_s$ exceeds $1/150$** relative to the target $n_s/3$. This is a sufficient bound. It makes no assumption that a path count measures elapsed time.

## A finite proof

The [integer lists](outside.py) assign a multiplier $k_s$ to each of 22 trials per observer and zero to the others. Form one coefficient for each directed contact

$$
c_e=\sum_s \left[150 k_s(3y_{se}-n_s x_{se})-3|k_s|x_{se}\right].
$$

Linear optimization found the lists. The replay checks the signed entries, path counts and these sums in integer arithmetic. Of the 322 directions contributing to either interval, 312 have both ends outside 131 and 170. The remaining ten can also be included.

| Observer | Nonzero multipliers | Sum of absolute multipliers | Minimum $c_e$ over active directions |
|---|---:|---:|---:|
| 170 | 22 | 642 | 432 |
| 131 | 22 | 6,118 | 213 |

If every error were at most $1/150$, then $150|3Y_s-n_s X_s|\le 3X_s$. Multiplying by $|k_s|$ and summing gives $\sum_e w_e c_e\le 0$. But every active coefficient is positive and positive first advances require some positive active weight. This contradiction proves the bound.

**Control.** Give unit weight to the two directions between 77 and 106 alone. On the 96 eight-buyer records this gives the required ratio in all 24 ordinary trials, all 24 with priority reversed, 12 of 24 with an added unit at 106 and none of 24 with an added unit at 77.

## What survives with signed weights?

We fitted one contrast across the full menu. For each stop let $N_{u,v}$ count receipts from $u$ at $v$ in its payment past. Compute

$$
S=3N_{77,100}-3N_{100,77}-3N_{106,77}
+9N_{260,215}+3N_{106,143}+5N_{219,174}+3N_{174,219}.
$$

At both observers the first advance is 9. The second is 36 on the 192 shorter trials and 39 on the 2,712 longer trials. Multiplying the differences by $2/3$ recovers both path counts. This is a check on the fitting records. The weights use neither observer’s own contacts.

At 170 on A/0-14-27-29-31-44-46-50 with one more unit at 106, the values from pulse 2 through pulse 8 are $-3,6,17,25,19,37,42$. A change of origin cannot remove the decrease from 25 to 19. The two selected intervals alone would miss it. Whether a different signed combination increases at every intermediate reading remains open here.

Run `python3 -IBS outside.py` in this folder. For the 96-trial exclusion the replay computes the two maximum path lengths directly. For the full signed comparison it uses the [four-entry decision](README.md#which-readings-can-they-compare), checked against those lengths by [the earlier replay](paths.py) and [the load controls](check.py). No service dates, physical delay estimates or new acquisitions are used.
