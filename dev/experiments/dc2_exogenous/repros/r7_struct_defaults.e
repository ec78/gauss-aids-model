/* R7 repro 1: default value of a struct matrix field never assigned,
   and whether a field name may start with an underscore. */
struct r7Ctl {
    matrix maxiter;
    string othnam;
    matrix exogenous;
};
struct r7Ctl c;
c.maxiter = 50;
print "exogenous unset: rows=" rows(c.exogenous) " cols=" cols(c.exogenous) " value=" c.exogenous;
print "scalmiss=" scalmiss(c.exogenous) " ==0: " (c.exogenous == 0);
print "othnam unset type=" type(c.othnam) " eq-empty=" (c.othnam $== "");
struct r7Ctl d;
d = c;
print "copied: " d.exogenous;
