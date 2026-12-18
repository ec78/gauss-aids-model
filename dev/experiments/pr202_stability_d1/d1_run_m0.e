new;
#include d1_includes.inc;
/* PR-202 D1 main study, model 0, dev seeds 1-30. Run from this directory:
   C:\gauss26\tgauss.exe -b -x d1_run_m0.e > out\run_m0_console.txt */
d1Model = 0;
d1Seeds = seqa(1, 1, 30);
#include d1_core.inc;
