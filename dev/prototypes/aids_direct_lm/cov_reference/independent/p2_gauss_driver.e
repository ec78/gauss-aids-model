new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirect.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectsym.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectmvp.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectcov.src;
#include ../dev/prototypes/aids_direct_lm/cov_reference/cov_datasets.src;
#include quaidsfixtures.src;
#include quaidsdgp.src;

proc (0) = writeMat(fname, header, x);
    local fh, lines, c;
    fh = fopen(fname, "w");
    if fh <= 0;
        errorlog "export_cov_inputs: cannot open " $+ fname;
        end;
    endif;
    call fputs(fh, header $+ "\n");
    lines = sprintf("%.17g", x[., 1]);
    c = 2;
    do while c <= cols(x);
        lines = lines $+ sprintf(",%.17g", x[., c]);
        c = c+1;
    endo;
    call fputs(fh, strjoin(lines', "\n") $+ "\n");
    call close(fh);
endp;

struct quaidsControl aCtl;
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.homogenous = 1;
outDir = "../dev/prototypes/aids_direct_lm/cov_reference/independent/gauss_out/";

k = 1;
k = 1;
do while k <= 2;
    { name, w, intcpt, prices, totexp, instr, clu } = _covDataset(k);
    mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl);
    if mOut.ok /= 1;
        errorlog "driver: MVP not ok on " $+ name;
        end;
    endif;
    cOut = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, clu);
    p = outDir $+ name $+ "_";
    writeMat(p $+ "braw.csv", "x", mOut.bRaw);
    writeMat(p $+ "uhat.csv", "x", mOut.u);
    writeMat(p $+ "theta.csv", "x", cOut.theta);
    writeMat(p $+ "vSW.csv", "x", cOut.vSW);
    writeMat(p $+ "vSWCR.csv", "x", cOut.vSWCR);
    writeMat(p $+ "vNV.csv", "x", cOut.vNV);
    writeMat(p $+ "vNVCR.csv", "x", cOut.vNVCR);
    writeMat(p $+ "vIG.csv", "x", cOut.vIG);
    writeMat(p $+ "vH1.csv", "x", cOut.vH1);
    writeMat(p $+ "vH1CR.csv", "x", cOut.vH1CR);
    writeMat(p $+ "vFullSW.csv", "x", cOut.vFullSW);
    writeMat(p $+ "vFullSWCR.csv", "x", cOut.vFullSWCR);
    writeMat(p $+ "seFull.csv", "x", cOut.seFull);
    writeMat(p $+ "seElas.csv", "x", cOut.seElas);
    writeMat(p $+ "elasVec.csv", "x", cOut.elasVec);
    writeMat(p $+ "jac.csv", "x", cOut.jac);
    writeMat(p $+ "scalars.csv", "x", cOut.swAvailHC|cOut.swAvailCR|cOut.swAvailable|cOut.uMaxDiff|cOut.bFullErr|cOut.nClusters|cOut.cHC|cOut.cCR);
    print "done " $+ name;
    k = k+1;
endo;
