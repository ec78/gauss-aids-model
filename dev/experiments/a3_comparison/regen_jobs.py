"""regen_jobs.py -- regenerate the job files run_a3.ps1 wrote to
out/jobs/*.e and out_pilot/jobs/*.e (not committed; they are the template
with four tokens filled in). Usage: python -I regen_jobs.py [out|out_pilot]
For every out*/c<cc>_r<first>_<last>.txt it writes
out*/jobs/c<cc>_r<first>_<last>.e from a3_job.template.e exactly as
run_a3.ps1 does: __C__ = cc, __RFIRST__ = first, __RLAST__ = last,
__OUTFILE__ = out*/c<cc>_r<first>_<last>.txt (CRLF line endings, one
extra final newline, as Set-Content writes). Verified byte for byte against
the 215 run copies before they were removed from the repository.
"""
import glob, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
d = sys.argv[1] if len(sys.argv) > 1 else "out"
tpl = open(os.path.join(HERE, "a3_job.template.e"), newline="").read().replace("\r\n", "\n")
n = 0
for f in sorted(glob.glob(os.path.join(HERE, d, "c*_r*_*.txt"))):
    name = os.path.basename(f)[:-4]
    c, r0, r1 = map(int, re.match(r"c(\d+)_r(\d+)_(\d+)$", name).groups())
    body = (tpl.replace("__C__", str(c)).replace("__RFIRST__", str(r0)).replace("__RLAST__", str(r1))
            .replace("__OUTFILE__", "%s/%s.txt" % (d, name)))
    os.makedirs(os.path.join(HERE, d, "jobs"), exist_ok=True)
    with open(os.path.join(HERE, d, "jobs", name + ".e"), "w", newline="\r\n") as fh:
        fh.write(body + "\n")   # Set-Content adds a final newline
    n += 1
print("wrote %d job files under %s/jobs" % (n, d))
