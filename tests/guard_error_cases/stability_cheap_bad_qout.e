/*
** Expected-failure guard test: quaidsStabilityDiagnostics() must reject a
** quaidsOut that was not returned by quaidsFit() (here an empty struct
** whose maxiter/linear/converged/iterations are not usable scalars).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsstability.src;
#include quaidsfixtures.src;

struct quaidsOut qOut;
qOut.maxiter = {};
d = quaidsStabilityDiagnostics(qOut);
print "guard did not fire";
