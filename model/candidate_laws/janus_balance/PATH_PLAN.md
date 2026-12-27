# Can a question reach across two contacts?

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. OPH-04 and OPH-09. Use the same interval calibrated on the [single contact](RING.md). Require a change of an endpoint question involving the far end with a generator containing adjacent terms only. Do not equate this with a freely propagating field.

## 1 · Substrate

Form disjoint paths of three by visiting centres in address order and taking the smallest two free neighbours of each free centre. Require no direct edge between endpoints. Use the smaller neighbour as receiver on 20 homes. Swap the roles on 80 homes. Only ordinary openings and the original contact service may be used. Keep all other homes active.

On successive openings the middle shares an orientation with the receiver and then a separate one with the sender. Each endpoint retains its private opening bit as an axial sign. Let $i,j$ be the corresponding bits at the centre, $a$ the centre's first acceptance sign. Retain the signed centre input with sign $ai$ on 4 if $i=j$, on 5 otherwise. Let $l,r$ be the two products of public masks in the same order. Predict the conditional spin table given all the openings. Show that its log has only adjacent terms. Check the obstruction when all edge terms commute.

## 2a · Observer measurements and effective fields

Ask both ends on 0 and the centre on 4 or 5 according as its first mask is positive or negative. Call these three axial readings $u,b,v$. For $g=1/\sqrt5$ and $s=(1+g)/2$, predict zero individual means and zero endpoint product. Predict $lub$ of mean $gs$ and $rbv$ of mean $g(1-s)$ for 4. For 5 keep the first mean and negate the second.

Test a fresh change of two [calibrated intervals](RING.md). The sender prepares the signed port $\tau u_1$ using its preceding mask and reads on 0 to give $\lambda$. At the next delivery the centre uses its own preceding mask $\gamma$ on port 8 and asks on 11 for $r\lambda=1$ and on 9 otherwise, giving $\beta$. The cut control always asks on 11. At the next delivery the receiver uses its preceding mask $\sigma$ on port 7. It asks on 5 for $l\beta=1$ and on 7 otherwise, with the original [change about 0](echo.py) in both cases. Call that answer $w$. Derive this protocol from the conditional log and check the full two-change observable on all product inputs independently of the record scores.

## 2b · Shared readings

The middle reads both direct streams. The two endpoints check their respective contact against the middle's received copy. The first and last homes agree on all opening reports. Score the six quiet means above in each centre group. Pool those groups for the seven fresh means.

| Score | Connected | Cut |
| --- | ---: | ---: |
| $\tau\lambda$ | $g$ | $g$ |
| $\gamma\beta$ | $s-1$ | $-1$ |
| $\gamma r\lambda\beta$ | $-s$ | 0 |
| $\sigma w$ | $g(1-g)/2$ | $g(1-g)/2$ |
| $\sigma l\beta w$ | $s$ | $s$ |
| $T=\mathbb E[\sigma\gamma lr\lambda w]$ | $-s^2$ | 0 |
| $W=\mathbb E[\sigma\gamma lr\tau w]$ | $-gs^2$ | 0 |

Use 128 releases per arm per size starting at $19000000+10000L+1000c$ for level $L$ and cut flag $c$. Cycle service order modulo three and check the first seed in all orders. Require all 76 means to meet simultaneous 95 percent radii $\sqrt{2\log(3040)/N}$ under independent tickets across disjoint paths. Require separated $T$ intervals between arms and an upper bound below zero on $T-gW$ only in the connected arm at both sizes. Audit every delivery. Keep all failed predictions, including the control.
