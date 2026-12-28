# Predicting a third emission and absorption line

Two independently prepared free atoms can measure the same internal transition in opposite directions. Let the upper and lower atomic rest energies, including their binding, be $U>L$, and use units with $c=1$. Prepare the upper atom at rest for spontaneous emission and the lower atom at rest for resonant absorption. In each trial require a single freely propagating null product or incident quantum, with the atom carrying the entire recoil. Energy and momentum conservation give

$$
2U E_{\rm em}=U^2-L^2=2L E_{\rm abs}.
$$

The harmonic mean of the two energies equals the rest-energy gap $U-L$. Their ratio $E_{\rm abs}/E_{\rm em}$ equals $U/L$. These statements require no constituent mass or adjustment for a fitted atomic recoil. An independent measurement of reversible internal work $W=U-L$ on those levels would give an apparent action per cycle $h=W/H$, where $H$ is the harmonic mean of the two ordinary frequencies. One gap sets the scale. A second independently measured gap tests it. This frequency interpretation assumes a common proportionality through zero for freely counted quanta.

**A test without the action scale.** For each increasing pair of levels, measure the emitted and absorbed frequencies $e,a$, with $0<e<a$. Compute

$$
H=\frac{2ea}{e+a},\qquad R=\frac{a}{e},\qquad
\frac{L}{h}=\frac{H}{R-1},\qquad \frac{U}{h}=\frac{RH}{R-1}.
$$

For three levels, the upper reading of pair 21 must agree with the lower reading of pair 32. If they agree, put $H_{31}=H_{21}+H_{32}$ and $R_{31}=R_{21}R_{32}$. Together they predict **both** lines of a third transition before either is seen,

$$
 e_{31}=\tfrac12 H_{31}(1+1/R_{31}),\qquad
 a_{31}=\tfrac12 H_{31}(1+R_{31}).
$$

For rest energies 8, 10 and 14 and unit action, the control supplies frequency pairs $(9/5,9/4)$ and $(24/7,24/5)$. They predict $(33/7,33/4)$. Simply adding the two emitted frequencies predicts a different line. With finite errors, propagate each permitted positive input interval through the shared middle-level constraint and both held predictions. Unresolved recoil allows $R=1$ in the interval and arbitrarily large reconstructed rest energies. Common frequency calibration errors should be propagated jointly. [Exact control](reciprocal.py)

Binding the atom to a support, unresolved additional radiation, thermal motion, imperfectly identified internal branches and external work during the optical event each change what recoil the two lines measure. Compare angular and frequency widths and use fresh matched rest preparations before assigning a pair. The rest energies here belong to the whole atomic preparation. The current chamber reports transition phases and spatial probabilities. It leaves the two isolated emission/absorption events and independent transition work open. [Chamber records](README.md)
