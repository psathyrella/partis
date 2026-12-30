# --allele-shm on the uncapped neighbour test (kcxcgi), for the present alleles it loses: does the upper bound against the neighbour rise above 0.1?
import json, subprocess, sys
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/'
cases = []
for O in [l.strip() for l in open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt')]:
    a = json.load(open(O + '/score-kcxc.json'))['f8i1-kcxc-t0.1']; b = json.load(open(O + '/score-kcxcgi.json'))['f8i1-kcxcgi-t0.1']
    for X in set(b['missing']) - set(a['missing']):
        cases.append((O, X))
print(len(cases), 'present alleles the uncapped neighbour test loses; testing the first 6 with --allele-shm')
for O, X in cases[:6]:
    out = '/tmp/dralph/alrm/af/checks/ashm.json'
    cmd = [sys.executable, '/tmp/dralph/alrm/af/i1v2.py', '--smooth-h', '--afrec', O + '/afrec-g.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '1000', '--groups-all',
           '--keep-clone-reads', '--stage3-null-w0', '--pooled-h', '--max-w', '50', '--min-lr-candidate', '3', '--cross-closest', '--proto-json', O + '/f8smlink-kcxc.json', '--removal-dir', O + '/allele-removal', '--outfname-i1', out]
    res = {}
    for extra in [[], ['--allele-shm']]:
        subprocess.run(cmd + extra, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        r = json.load(open(out))['i1_results'].get(X)
        res['with' if extra else 'without'] = min(((t['rho_up'], t['N'], round(t['rho'], 3)) for t in r['tests']), default=None) if r else None
    print('%-75s %-15s lowest upper bound (bound, neighbour, rho): without %s | with --allele-shm %s' % (O[len(B):][:75], X, res['without'], res['with']))
