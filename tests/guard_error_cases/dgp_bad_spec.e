/*
** Expected-failure guard test: _quaidsDGPCheckSpec() (tests/quaidsdgp.src,
** roadmap stage E1) must reject a malformed hand-built spec with a clear
** message instead of a generic indexing error. Here: an old 20-field spec
** (the pre-review layout), which is too short.
*/

new;
#include quaidsdgp.src;

spec = _quaidsDGPSpec(1);
spec = spec[1:20];
{ w, d, p, x, z, tp } = _quaidsDGPGenerate(spec, 1);
print "UNEXPECTED: malformed spec accepted";
