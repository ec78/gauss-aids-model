/* R7 repro 2: empty matrix concatenation and seqa(.,.,0) */
a = ones(3,2);
e = {};
print "rows(e)=" rows(e) " cols(e)=" cols(e);
x = a~e;
print "a~e cols=" cols(x);
trap 1,1;
s = seqa(1,1,0);
trap 0,1;
print "seqa(1,1,0) scalmiss=" scalmiss(s);
z = zeros(3,0);
print "zeros(3,0) done";
