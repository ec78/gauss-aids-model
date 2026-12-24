/*
** export_cov_inputs.e -- writes the inputs of the two Python
** replicas (independent/p2_independent_replica.py and sym_cov_reference.py): for each P2 dataset the
** data, the MVP's symmetric estimate bRaw and its first-stage residual
** u-hat = mOut.u, at %.17g (protocol v2 section 12 P2: the replica's inputs
** are fixed to GAUSS output, so optimizer differences cannot enter).
** Nothing else is exported: the replica builds Z, the residuals,
** Jacobian, covariances and elasticities itself from the protocol's
** equations.
**
** Datasets (A1 protocol P2; see README.md here):
**   blanciforti -- tests/fixtures/published/blanciforti86_food32.csv,
**                  n = 4, T = 32, no shifter, clusters ceil(t/4) (8)
**   d01s5       -- tests/quaidsdgp.src _quaidsDGPDraw(1, 5): catalogue
**                  design D01 BASE-AIDS, seed 5, n = 5, T = 3000, one
**                  shifter d, clusters ceil(t/30) (100).
**
** Run once from tests/ (regenerates committed files):
**   tgauss -b -x ../dev/prototypes/aids_direct_lm/cov_reference/export_cov_inputs.e
*/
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
outDir = "../dev/prototypes/aids_direct_lm/cov_reference/";

k = 1;
do while k <= 2;
    { name, w, intcpt, prices, totexp, instr, clu } = _covDataset(k);
    mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl);
    if mOut.ok /= 1;
        errorlog "export_cov_inputs: MVP returned no result on " $+ name;
        end;
    endif;
    if rows(intcpt)*cols(intcpt) == 1;
        dat = w~prices~totexp~instr~clu;
        hdr = strjoin(("w" $+ ftocv(seqa(1,1,cols(w)),1,0))', ",") $+ ","
            $+ strjoin(("p" $+ ftocv(seqa(1,1,cols(w)),1,0))', ",") $+ ",lnx,z,cluster";
    else;
        dat = w~prices~totexp~instr~intcpt~clu;
        hdr = strjoin(("w" $+ ftocv(seqa(1,1,cols(w)),1,0))', ",") $+ ","
            $+ strjoin(("p" $+ ftocv(seqa(1,1,cols(w)),1,0))', ",") $+ ",lnx,z,d,cluster";
    endif;
    writeMat(outDir $+ "cov_input_" $+ name $+ "_data.csv", hdr, dat);
    hdr = strjoin(("eq" $+ ftocv(seqa(1,1,cols(mOut.bRaw)),1,0))', ",");
    writeMat(outDir $+ "cov_input_" $+ name $+ "_braw.csv", hdr, mOut.bRaw);
    writeMat(outDir $+ "cov_input_" $+ name $+ "_uhat.csv", "uhat", mOut.u);
    print "exported " $+ name;
    k = k+1;
endo;
