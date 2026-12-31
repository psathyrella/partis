# copy the allele-finding experiment code (py and sh, no outputs) from /tmp/dralph/alrm/af into <repo>/experiments/allele-finding/: copy_to_repo.py <repo>
import os, sys, shutil, glob
src, dst = '/tmp/dralph/alrm/af', os.path.join(sys.argv[1], 'experiments/allele-finding')
n = 0
for d in [''] + [s for s in ['lowx', 'truth', 'nonb', 'xgene', 'checks', 'timing', 'null', 'null2', 'null2-h', 'wdist', 'wdist-h', 'clonesp', 'fig', 'real2', 'heldout-scripts', 'halves', 'real3'] if os.path.isdir(os.path.join(src, s))]:
    for f in sorted(glob.glob(os.path.join(src, d, '*.py')) + glob.glob(os.path.join(src, d, '*.sh'))):
        out = os.path.join(dst, d, os.path.basename(f))
        os.makedirs(os.path.dirname(out), exist_ok=True)
        shutil.copy2(f, out); n += 1
for f in ['/tmp/dralph/alrm/clonal/summ_tags.py']:
    shutil.copy2(f, os.path.join(dst, 'clonal-' + os.path.basename(f))); n += 1
print('%d files' % n)
