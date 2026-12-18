new;
#include d1_includes.inc;
/* PR-202 D1 main study, model 1, dev seeds 1-30. Run from this directory:
   C:\gauss26\tgauss.exe -b -x d1_run_m1.e > out\run_m1_console.txt */
d1Model = 1;
d1Seeds = seqa(1, 1, 30);
#include d1_core.inc;
