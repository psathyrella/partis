# copy the work log, report, plan and prototype scripts to /fh/fast, each after a dated backup of the copy there: sync.py [tag]
import shutil, os, sys, time
F = '/fh/fast/matsen_e/dralph/partis-germline-inference'
tag = sys.argv[1] if len(sys.argv) > 1 else time.strftime('%Y%m%d-%H%M')
pairs = [('/tmp/dralph/alrm/af/OVERNIGHT.md', F + '/af/OVERNIGHT.md'), ('/tmp/dralph/alrm/af/REPORT.md', F + '/af/REPORT.md'), ('/tmp/dralph/alrm/plan.md', F + '/plan.md')] + \
        [('/tmp/dralph/alrm/af/' + s, F + '/af/scripts/' + s) for s in ['levelfree-frozen8.py', 'link.py', 'i1v2.py', 'protoplots.py', 'go.py']]
for src, dst in pairs:
    if not os.path.exists(src):
        print('missing', src); continue
    if os.path.exists(dst):
        if open(src, 'rb').read() == open(dst, 'rb').read():
            print('same   ', dst); continue
        b, e = os.path.splitext(dst)
        shutil.copy2(dst, '%s-before-%s%s' % (b, tag, e))
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copy2(src, dst)
    print('copied ', dst)
