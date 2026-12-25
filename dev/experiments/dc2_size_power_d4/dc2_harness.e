/*
** dc2_harness.e -- D-C2.4 run harness, one cell per process (protocol
** dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md v1, sections 4-11).
**
** Normally started by run_dc2.ps1, from this directory:
**   tgauss -b -x dc2_harness.e
** It reads the job from dc2_job.txt (one number per line):
**   mode   0 smoke | 1 study | 2 determinism
**   cell   cell number c (section 5)
**   nr     number of replications that follow
**   r_1 .. r_nr  replication indices (ascending)
** The seeds are derived from (mode, c, r) by dc2_lib.src (_dc2Seed) and
** checked by the seed guard before any data are generated. Output:
** <outroot>/cells/cNNN.csv.tmp (determinism: <outroot>/determinism/),
** renamed by the runner when complete, and one HARNESS line appended to
** <outroot>/run_log.txt (outroot = out_smoke for smoke, out otherwise).
*/
new;
#include dc2_includes.inc

job = csvReadM("dc2_job.txt");
if rows(job) < 4 or cols(job) /= 1;
    print "DC2 HARNESS: malformed dc2_job.txt";
    end;
endif;
if job[3] /= rows(job) - 3;
    print "DC2 HARNESS: malformed dc2_job.txt (nr does not match)";
    end;
endif;
_dc2RunCell(job[1], job[2], job[4:rows(job)]);
