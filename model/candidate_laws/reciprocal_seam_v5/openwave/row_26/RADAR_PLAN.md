# Can one observer test the radial law with echoes alone?

**2b · Plan before generating the controls.** Suppose a static
observer tracks an immediately returning reflector travelling freely
outwards. Use the observer's own send and receive times only. In a
static patch with reciprocal time and radial coefficients in areal
coordinates, test for the sign of the inverse-radius term even in
the presence of unknown constant, linear and quadratic terms.
Use the third divided difference of $p=1-v^2$ in the coordinate
$s=\int p\,d\rho$, where $\rho$ is radar range and $v$ its rate.
Take the first four samples for the sign, the fifth to recover the
radial offset when identifiable, and predict the sixth return. Test
the sign with a finite clock bound and a stated smoothness class.

**2a · Controls and limits.** Use synthetic flat, uniform, linear,
positive and negative compact examples and a mixture. Allow a driven
reflector in flat space as a confounder. Test whether another spatial
geometry could give exactly these echoes. Keep identification of
the marks, freedom from extra driving and optical calibration open
in [the actual World release](RAY_TRANSPORT.md). A matching sequence
of appointments alone cannot validate a light echo.
