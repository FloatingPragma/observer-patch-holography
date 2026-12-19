# Can the long wavelength response stay positive?

**2a · Last spatial check on both sealed L3 surveys.**
The [full sign test](MIXED.md) permits negative directions
concentrated at individual corners. The [duration comparison](duration.json)
also shows falling average response on L3-717002. The following
exploratory question changes the resolution. For each history
separately, use the whole run and four successive quarters on
aligned active labels, with endpoints rounded down. No selection
of intervals by responses.

Use the ordinary unweighted graph Laplacian on the delivered
corner adjacency. Remove the constant. Use the first 3, 8,
15, 24 and 35 eigenvectors with positive eigenvalues, requiring
a spectral gap after each retained space. For each panel and
space, estimate the time average of the second variation
restricted to those directions, with all other variations zero.
Give a simultaneous lower limit on its smallest eigenvalue and
an upper limit on its largest via the Gaussian error matrix.
Check the scalar hypothesis on the first three modes separately
using a trace-free Gaussian test of the mean and a test of
the separate trace-free matrices throughout each history.
Compare means of the first and last quarters using the same
bounds. Use 0.01 across 50 norm bounds, ten mean tests and
two tests over individual labels.

**2b · Meaning.** A positive lower limit would permit an
effective positive quadratic response restricted to these
patterns on that time average. It would supply no travel
time, no propagation equation, no radial scale and no
claim that omitted modes can be integrated out dynamically.
The three smooth graph modes are defined here on the full
sphere. Do not equate them with the local cell's slow band
or a measured dimension.
