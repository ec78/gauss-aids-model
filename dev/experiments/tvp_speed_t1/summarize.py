import sys,re
for f in sys.argv[1:]:
    print("==",f)
    for line in open(f,errors='replace'):
        if line.startswith(("T1_UNIT","T1_WHOLE")):
            print(re.sub(r"\s+"," ",line.strip()))
        elif line.startswith("T1_VAR"):
            v=line.split()[1:]
            def g(i):
                x=v[i]; return float(x) if x!='.' else None
            iv,mode,alg,sw,covt,ls,gm=[v[i] for i in range(7)]
            rc,it,nl,nlg,nu,tf=[g(i) for i in range(7,13)]
            cm=g(14); sm=g(20); dll=g(21); dq=g(22); marg=g(23); llf=g(24)
            fmt=lambda x:'.' if x in ('.',None) else str(int(float(x)))
            print(f"v{fmt(iv):>2} mode={fmt(mode)} alg={fmt(alg)} sw0={fmt(sw)} cov={fmt(covt)} ls={fmt(ls)} gm={fmt(gm)} | rc={rc:.0f} it={it:.0f} lfn={nl:.0f} grad={nlg:.0f} | fit={tf:.2f}s cmlmt={cm:.2f}s smooth={sm:.3f} | dLL={dll:.2e} dQrel={dq:.2e} LL-LLtrue+tol={marg:.3f} LL={llf:.6f}")
        elif 'rror' in line or line.startswith("T1_DONE"):
            print(line.strip()[:120])
