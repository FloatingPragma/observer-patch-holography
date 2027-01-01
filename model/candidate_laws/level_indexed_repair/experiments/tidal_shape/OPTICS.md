# Predicting a light comparison from free motion

**2a and 2b · Conditional implication.** Three observers at one
event can use local changes of shape to predict how neighbouring
light rays accelerate relative to each other there. Five well
chosen observers can predict that comparison in every direction.
The prediction includes the directional distortion that an
entropy test of Ricci alone leaves open.

## Three local readings

Match the two pilot phases and check their opposition as in
[the original comparison](README.md). O sees B moving along the
forward pilot and C moving against it. Each measures a shape
response, with [spin removed](FIVE.md) or independently bounded.
The inputs are local. No observer dates another observer's
measurement by a common clock.

Use the common effective Lorentzian account and deviation law
at this event. In each observer's orthonormal axes write

$$
 M_{AB}=\frac{K_{AB}-K_{11}\delta_{AB}}{\omega^2},
 \quad A,B\in\{2,3\},\quad
 x=\frac{(\omega_-/\omega_+)_{\rm local}}
          {(\omega_-/\omega_+)_O}=\frac{1+v}{1-v}.
$$

Here $\omega$ is the local **forward** pilot frequency. Match
the transverse axes, including handedness, to compare the shear.
For the trace alone $-\operatorname{tr}M=Y$ needs only the
pilot line. No transverse orientation is needed.

Put $n_\pm=O\pm e_1$ and $L(n)_{AB}=-R(n,e_A,n,e_B)/\omega_O^2$.
These null vectors have unit energy relative to O. Since
$u=\gamma(O+v e_1)$ and $\omega=\gamma(1-v)\omega_O$,
$\omega_O u/\omega=(x n_++n_-)/2$.
The longitudinal $K_{11}$ is invariant under this boost.
Consequently **$M(x)$ is quadratic**. Its quadratic coefficient
is $L(n_+)/4$ and its constant coefficient is $L(n_-)/4$.
All of the longitudinal subtraction enters the linear term.

For $x_O=1,x_B=9,x_C=1/9$ the two optical predictions are

$$
 L(n_+)=\frac{9M_B+81M_C-90M_O}{160},\qquad
 L(n_-)=\frac{M_B+729M_C-90M_O}{160}.
$$

The asymmetric weights matter because the same forward phase
normalizes both comparisons. Reserve a fourth observer with
$x=4$. Its predicted $M$ is $(350M_O+21M_B-243M_C)/128$.
For independent entry errors bounded by $e$ and exact frames,
the forward and reverse bounds are $9e/8$ and $41e/8$.
Use the actual ratios for interpolation and bound axis and
ratio errors separately. Nearly coincident ratios can defeat
the test.

## What an entropy measurement could predict

With the stated sign convention, $-\operatorname{tr} L(n_+)$ is
$\operatorname{Ric}(n_+,n_+)/\omega_O^2$. Apply the same forward
weights to the three $Y$ readings. Under the [finite small-ball
hypotheses](README.md#ten-perspectives-and-the-part-of-the-source-they-can-distinguish)
the result must agree with

$$
 \frac{\kappa}{\omega_O^2}
 \left[\frac{81}{160}T(B,B)+\frac{9}{160}T(C,C)
                   -\frac{90}{160}T(O,O)\right]
 =\frac{\kappa}{\omega_O^2}T(n_+,n_+)
$$

within $(81 E_B+9 E_C+90 E_O)/(160\omega_O^2)$ before
instrument errors. The weights swap after frequency conversion.
They sum to zero, cancelling the common longitudinal response
and any metric term. A beam parallel to $n_+$ gives zero in
this contraction. Reverse the beam to test a nonzero response.
A rest-frame report entropy alone supplies neither the three
fixed-volume balances nor the stress comparison.

This predicts the **local** forcing term for a narrow light
bundle. Comparing a distant image or a bent bearing also needs
the identified light path, transported directions, frequency
transfer and boundary data along it. An absolute delay and the
unfitted source strength require their own measurements.

## How many perspectives determine all directions?

Use [the ten velocities](README.md#ten-perspectives-and-the-part-of-the-source-they-can-distinguish)
and keep O, the three positive axis boosts $(5,4e_j)/3$ and the
mixed boost $(3,2,2,0)$. Convert each traceless response to
one pilot unit by the local ratios and O's comparison between
pilot lines. Register the axes by the corresponding pure boosts
or measure the residual rotations. Direct transfer and transfer
through another observer must give the same reading.

Suppose two descriptions agree on the first four shapes. In their
difference each of the four full tides is isotropic. Comparing the
sectional curvature of each pair of timelike directions from both
ends equates those four isotropic coefficients. Subtract the
corresponding constant-curvature tensor. All four full tides now
vanish. In the basis of these four velocities this kills every
entry with a repeated index, by polarization and the curvature
symmetries. Only

$$
 A=R_{1234},\qquad B'=R_{1324},\qquad C'=R_{1423},
 \qquad A-B'+C'=0
$$

remain, with indices now numbering the four velocities. This
leaves two independent differences even with perfect measurements.
Dependent quadruples cannot do better by continuity of the
rank minors.

The fifth velocity has coordinates $a=(-2,3/2,3/2,0)$ in that
basis. Its full residual tide also vanishes by pair comparison.
The 34 and 24 entries give $a_1a_2(B'+C')=0$ and
$a_1a_3(A-C')=0$. Thus all three entries vanish. The only remaining
freedom is constant curvature at this event. It contributes zero
to every null tide. It could still affect other comparisons.

Run **python3 -IBS optics.py**. The [exact calculation](optics.py)
checks both rays and the fourth observer on all twenty independent
curvature columns. It selects 19 independent shape readings in the
five frames and predicts the six unused readings there and all 25
in the other five frames. The largest absolute row sum for those
25 is $459/8$ for this choice of 19 inputs. This is the sharp
independent equal-error multiplier for that inverse. These are
algebraic checks. The five moving laboratories, matched null pilots
and transferable free ranges remain to be established in the records.
