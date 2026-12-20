# Can the receiver predict a later reading?

[Plan](FORECAST_PLAN.md) · [Raw forecasts](forecast.json)
· [Correction plan](FILTER_PLAN.md) · [Sequential forecasts](filter.json)
· [Which wave failed](WAVE.md)

## 1 · What the reader knows

The survey is the [weighted five-component projection](WAVE.md)
at receiver 0. Each transfer and reported loop impulse at label t
is available to the decoder for predicting the next opening in
the settled record. The initial electric reference is zero.
The angular basis, meter variances, transfer unit and loop weights
are supplied. We check the timing by changing the hidden later
inputs and verifying that every earlier forecast stays fixed.

Each subsequent test group has a separate plan committed after
the preceding results. The two groups below have six previously
unused ordinary starts each. Results for older starts are
retrospective. The upper bound for an incorrect detection is
0.01 within each planned group under the stated noise hypotheses.

## 2a · Add up the observed impulses

The [first reader](forecast.py) predicts the next opening by
adding every earlier transfer J and reported kick H through t.
It has no access to opening averages. Compare adding J alone,
predicting H from the first measured H and the surface step,
and predicting zero. Values are root mean square errors per
component on openings 2 through T. Smaller is better.

| Start | T | J and H | J alone | Surface | Zero | Surface z | Linear drift z | Transfer z |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1932001 | 242 | 5.72 | 3.00 | 2.46 | 2.01 | 1.75 | 8.75 | 26.38 |
| 1932002 | 79 | 2.35 | 2.27 | 3.01 | 1.94 | 5.86 | 5.41 | 12.57 |
| 1932003 | 9 | 1.94 | 1.97 | 1.95 | 1.87 | 0.11 | −0.58 | 1.93 |
| 1932004 | 422 | 7.21 | 3.07 | 2.55 | 1.94 | 3.48 | 5.85 | 40.88 |
| 1932005 | 12 | 2.08 | 2.03 | 2.23 | 2.02 | −0.41 | 1.32 | 2.89 |
| 1932006 | 66 | 2.85 | 2.39 | 2.45 | 1.85 | 1.80 | 4.62 | 6.69 |

**The full sum loses to zero on all six.** Its loop errors
accumulate. With indices starting at zero the error covariance
between openings i and j is $\min(i,j) Q+3I\,1_{i=j}$.
All six total error checks survive with that allowance.
The [audit](test_forecast.py) also checks this using a
triangular whitening calculation.

The three z scores ask about information in the prediction.
Use the whole delivery for this comparison after forecasting.
At the surface frequency, project the forecast off every
homogeneous solution and the common driven column. Use its
remaining unit direction as a contrast of the observed Y,
divided by √3. Repeat with zero restoring force, which allows
a linear drift. For the final column use the normalized sum
of kicks against Y minus the accumulated transfer. Under the
respective null the score is standard normal conditional on
the forecast inputs. The opening errors are independent of
all those inputs. The one-sided cutoff is about 3.403, using
0.01/30. Two, four and four starts respectively resolve these
contrasts. This does not imply correct amplitude.

## 2b · Update with the preceding electric survey

The [second reader](sequential.py) uses the preceding electric
surveys to control the accumulating error. Begin with forecast
$F_1=0$ and covariance $P_1=0$. Given an opening average $Y_t$,
make the update

$$
 K_t=P_t(P_t+3I)^{-1},\qquad
 F_{t+1}=F_t+K_t(Y_t-F_t)+J_t+H_t,\qquad
 P_{t+1}=(I-K_t)P_t+Q .
$$

This uses the [instrument noise](WAVE.md) and requires no fitted
signal covariance. The unscaled forecast error is a linear combination
of independent measurement errors. The update removes its
component predictable from the current innovation. Hence the
normalized innovations are independent standard normals under
the balance, with covariance $P_t+3I$ before normalization.
The [independent batch check](test_sequential.py) uses all
earlier readings at once. All six innovation tests survive.
The alternative half forecast uses $F_t/2$ only at output.
The factor one half was chosen before this group ran. It
has no fundamental calibration.

| Start | T | Full | Half | Zero | Resolved improvements |
|---|---:|---:|---:|---:|---|
| 1942001 | 122 | 1.976 | 1.887 | 1.975 | None |
| 1942002 | 367 | 1.937 | 1.844 | 1.943 | Full and half over omitting transfers, half over zero |
| 1942003 | 54 | 1.995 | 1.950 | 2.185 | Half over zero |
| 1942004 | 178 | 1.974 | 1.848 | 1.909 | None |
| 1942005 | 67 | 1.807 | 1.727 | 1.858 | None |
| 1942006 | 68 | 1.996 | 1.896 | 1.987 | None |

Each sequence has four controls. Predict zero or use the
same gain schedule omitting transfers, loops or both.
No start resolves an improvement over the version omitting
only loops or the version omitting both inputs. On four starts
the full forecast has larger raw error than its version
omitting only loops. The unconstrained stable frequency test
excludes one history here and two in the preceding group.

### What a resolved difference means

For predictions F and G fixed by earlier data, measure the
loss difference Δ as the sum of squared errors of G minus
those of F. Let D be the same difference against the ideal
signal, with both realized forecasts unchanged. Then Δ−D is
the sum of twice each fresh opening error dotted with F−G.
Conditional on the past, its increment has variance
$12\|F-G\|^2$. Denote their sum by V. Conditioning successively
gives expectation one for
$\exp(\lambda(\Delta-D)-\lambda^2 V/2)$.
With $\lambda=1/12$, a one-sided lower confidence bound for D
is $\Delta-V/24-12\ln(1/\alpha)$, using $\alpha=0.01/60$.
The lower bound for half versus zero is 248.2 on 1942002
and 77.1 on 1942003 in summed squared meter units. On
1942001 it is −2.0. Only a positive lower bound counts.

These results concern electric readings on records agreed by
0 and 319. They do not calibrate the distance of the reporting
origins from either observer.
