/*
** Expected-failure guard test: _quaidsDGPGenerate() (tests/quaidsdgp.src,
** roadmap stage E1) must stop with a clear error rather than return a
** data set with nonpositive shares. A hand-built spec with share noise far
** larger than the reference shares (sd 0.5 against shares of 0.2) is
** certain to produce a negative share at T = 3000.
*/

new;
#include quaidsdgp.src;

spec = _quaidsDGPSpec(1);
spec[9] = .5;
{ w, d, p, x, z, tp } = _quaidsDGPGenerate(spec, 1);
print "UNEXPECTED: generator returned invalid data without stopping";
