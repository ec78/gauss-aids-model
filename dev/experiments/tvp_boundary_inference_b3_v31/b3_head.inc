/*
** b2_head.inc -- common job prologue (after the template's substituted
** constants): the design row every job prints, so the analyzer can check
** that every job of a (cell, slot) rebuilt the same Z, y and H.
**   B2_DESIGN cell slot dataSeed tobs k_states sum(y) sum(lx) sum(H) qsc
*/
format /re 24,16;
print "B2_DESIGN" cell slot dataSeed tobs k_states sumc(sumc(y)) sumc(sumc(lx)) sumc(sumc(H)) qsc;
