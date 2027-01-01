# What happens between the complete steps?

**2a and 2b · Bounded Level 202, seed 1486.** Keep the [measured period pairs](books.json.gz) after each half of the operation. At this spacing every nonconstant real function of the pair fails a reflection test on the recorded sweep. This comparison uses the actual sequence of choices in the [plan](plan.py).

## Two observers count changes

Observers 19 and 40 each count turns through their own three doors. Number the windows from zero and encode the two periods as 0 if both are four, 1 if only 19 records two, 2 if only 40 records two, and 3 if both record two. Keep the 80 openings once each. Both receipt priorities produce identical sequences. Every one of the 100 windows has the same histogram, with 12, 21, 21 and 26 occurrences of the labels in that order.

Use four consecutive windows $a,b,c,d$, starting at every index 26 through 96 of the test sweep. Take $f$ to be one if the periods differ and zero otherwise. The change $f(c)-f(d)$ reflects across the central gap to $f(b)-f(a)$. Their product is positive 515 times, negative 597 times and zero 4,568 times. The sum is **−82**. Gap reflection positivity would require a nonnegative mean. Restricting to the 36 even starts gives 277 positives, 365 negatives and 2,238 zeros. This failure already occurs when every first window begins a complete step.

## Could another reading pass?

For any real $f$ write $R$ for the sum of the products $(f(b)-f(a))(f(c)-f(d))$. By expansion,

$$
2R=-\sum_{i<j} w_{ij}(f(i)-f(j))^2.
$$

Each four-window record adds one for each occurrence of the unordered pairs $bc,ad$ and subtracts one for $bd,ac$. Ignore pairs of identical labels. The [checker](gap.py) gives these coefficients.

| Starts | 01 | 02 | 03 | 12 | 13 | 23 |
|---|---:|---:|---:|---:|---:|---:|
| All 71 | 29 | 46 | 271 | 331 | 64 | 25 |
| Even 36 | 32 | 54 | 134 | 165 | 69 | 21 |

Every weight is positive, so $R$ is negative for every nonconstant $f$. This is a test of the exact window frequencies. It does not exclude a stochastic process that sometimes produces such a finite sweep or an interpretation retaining the drive phase explicitly. The positive transfer on complete steps uses its own sampling and command assumptions. These measurements carry no common duration conversion.

Run `python3 -IBS gap.py` here.
