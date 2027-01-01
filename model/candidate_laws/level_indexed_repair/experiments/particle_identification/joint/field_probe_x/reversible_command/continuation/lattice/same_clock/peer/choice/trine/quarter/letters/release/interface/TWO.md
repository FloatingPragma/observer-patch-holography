# Two clocks predict J's comparison

**2a and 2b · Matched preparations, two separate registrations.** On the twelve [standard enrollments](../../../device.py) a laboratory can predict how often the first two branches report the **same split status** to J. It needs just two local clock comparisons on separate trials. Grants and commands stay fixed within each setting. No station has to disclose how two entries in its private book compare.

[Native records](two.json.gz) · [Acquisition](two.py) · [Check](check_two.py) · [What changes with the observer set](REGISTRATION.md)

The next reader can make this comparison alone. Its first receipt already carries a copy of the outlet sign. [A change of preparation](ENTROPY.md) distinguishes its information from what the controller learns.

## How the readers do it

Give each V two units as in direct N. In one series register the other V writer on B and in another the other V writer on C. These are the writers in the third column of the [writer table](REGISTRATION.md#what-a-single-registration-adds). Each series uses the outlet Y of that branch and its next reader on the way to J.

| Placement | Branch | Writer | Outlet Y | Reader |
|---|---|---:|---:|---:|
| Complete Level 4 | B | 116 | 26 | 31 |
| Complete Level 4 | C | 70 | 78 | 73 |
| Level 202 widths five and six | B | 33360918 | 33360902 | 33360897 |
| Level 202 widths five and six | C | 32677366 | 32676910 | 32676907 |

After ordinary service settles, give the gate four units and permit three issues, V three units and two issues, Y four units and three issues. Stop there. The grants, the order of permissions and the use of a settled preparation are supplied. This follow-up uses eight actual payments per trial. It has no sign-dependent decision.

Y reads plus on mask 5 and minus on 7 at its first receipt. The reader uses its second receipt, reporting plus for writer credit zero and minus for one. Count a match if these two signs agree. On B their product is $y_1(y_0d_C)=d_B d_C$. On C it is $w(u d_A)=d_A d_C$. Here $d_i$ is plus when the two first signs at pair $i$ agree and minus when they differ. There is no time conversion between books.

## Prediction and failure control

On each supported split number 1, 2, 5, 6 or 7, C must split if A and B have equal split status. In that case both A and B split too. Thus at least one of A and B always agrees with C on split status. Inclusion and exclusion give

$$
P(d_A=d_B)=P(\text{B match})+P(\text{C match})-1.
$$

The two series require the **same preparation distribution**. They need no pairing of individual draws. On each placement both traversal orders agree in all 128 native trials. The [earlier J books](../../books.json.gz) give the last column independently, from the order of the reports after J's third receipt. This is a retrospective test. The prior books and permitted split numbers were already known.

| Preparation, either pole | Tickets per pole | B matches | C matches | Predicted equal at J | J reads equal |
|---|---:|---:|---:|---:|---:|
| Z | 32 | 24 | 24 | 16 | 16 |
| L, R, M or N | 32 | 20 | 20 | 8 | 8 |
| T | 64 | 28 | 52 | 16 | 16 |

On split numbers 3 and 4 neither match occurs, yet J reads agreement. The formula then gives the impossible probability $-1$ for a source concentrated there. The check finds exactly these **16 failures among 64 instructions** per placement. Split number 0 is also outside the enrollment and happens to agree. These frequencies come from a weighted census. A supplied distribution is still needed.

## Why two writer choices suffice for the whole enrollment

Now use all direct choices for the same two registrations. Selecting the U outlets on B and C in place of their V outlets gives $d_C$ and $d_A$ respectively when multiplied by the corresponding writer signs. Consequently one can measure the means of the five columns below, including normalization.

| Split | 1 | $d_C$ | $d_B d_C$ | $d_A$ | $d_A d_C$ |
|---|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | −1 | −1 |
| 2 | 1 | 1 | −1 | 1 | 1 |
| 5 | 1 | −1 | −1 | −1 | 1 |
| 6 | 1 | −1 | 1 | 1 | −1 |
| 7 | 1 | −1 | 1 | −1 | 1 |

The columns are independent, so these means determine the distribution on splits. The eight original direct product means are the sign transform of the differences between positive and negative U product weights at each split. Inverting by orthogonality determines those differences. The four orientations within a given split and U product are equiprobable on every enrollment. This reconstructs all ticket probabilities, giving the exact [diagonal calibration](REGISTRATION.md#why-the-standard-preparations-now-fit).

For the twelve enrollments, the full table of instruction probabilities has rank eight. The replay computes exact ranks for products of the visible signs. Direct choices alone give four. No single one of the nine writers gives more than six. The B and C pair gives eight. Thus two writer choices are minimal **for identifying these distributions** within this menu. This does not prove that a positive representation requires two writers.

Run `python3 -IBS check_two.py` and `python3 -IBu two.py` with the [native dependencies](../../../../../../two_returns/README.md#replay) for the second command. The two registered N comparisons were run in the native kernel. The proof for all direct choices uses the [archive continuations](registration.py).
