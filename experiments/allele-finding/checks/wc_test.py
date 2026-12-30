# --weight-carriers on a few af1-rec runs without the 23-mutation cap: new alleles called, with and without it, against the truth
import subprocess, sys, json
R = '/tmp/dralph/alrm/af/rep/af1-rec/'
for rel in ['F1/IGHV4-39_01/nsnp-3/template-present/new-0.05/mm-2/seed-1', 'F1/IGHV4-39_01/nsnp-3/template-absent/mm-2/seed-1', 'F1/IGHV4-39_01/nsnp-6/template-present/new-0.2/mm-2/seed-1', 'F4/A-B/mm-2/seed-1']:
    O = R + rel
    sim = json.load(open(O + '/score.json'))['sim']
    for wc in [[], ['--weight-carriers']]:
        out = '/tmp/dralph/alrm/af/checks/wc.json'
        subprocess.check_call([sys.executable, '/tmp/dralph/alrm/af/levelfree-frozen8.py', '--afrec', O + '/afrec-g.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '1000', '--groups-all',
                               '--consensus-extend', '--smooth-h', '--keep-clone-reads', '--stage3-null-w0', '--pooled-h', '--max-w', '50', '--min-lr-candidate', '3', '--cross-closest', '--outfname', out] + wc,
                              stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        sc = json.loads(subprocess.run([sys.executable, '/tmp/dralph/alrm/af/score.py', json.load(open(O + '/score.json'))['run'], O, out], capture_output=True, text=True).stdout)['wc']
        p = json.load(open(out))
        calls = ['%s+%s rho %.3f' % (g, '.'.join('%d%s' % tuple(pb) for pb in na['snps']), na['rho']) for g, gfo in p['genes'].items() for na in gfo['new']]
        print('%-58s %-20s missing %s spurious %s | calls %s' % (rel, 'weighted' if wc else 'unweighted', sc['missing'], sc['spurious'], calls))
