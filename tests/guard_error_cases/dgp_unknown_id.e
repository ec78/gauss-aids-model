/*
** Expected-failure guard test: _quaidsDGPSpec() (tests/quaidsdgp.src,
** roadmap stage E1) must reject a design id outside 1.._quaidsDGPCount()
** instead of silently returning the baseline spec.
*/

new;
#include quaidsdgp.src;

spec = _quaidsDGPSpec(_quaidsDGPCount() + 1);
print "UNEXPECTED: unknown design id accepted";
