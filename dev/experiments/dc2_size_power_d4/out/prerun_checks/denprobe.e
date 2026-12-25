x = 1e-310;
print "" $+ sprintf("%.17g", x);
print "" $+ sprintf("%.17g", 2.5e-308);
print "" $+ sprintf("%.17g", 0);
print "isden " $+ ftos(x > 0, "%*.*lf", 1, 0);
