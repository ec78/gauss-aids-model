/* R7 repro 4: a proc body that references an undefined proc, never called */
proc (1) = r7Caller(x);
    if x;
        retp(r7NeverDefined(x));
    endif;
    retp(0);
endp;
print "r7Caller(0) = " r7Caller(0);
