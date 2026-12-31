# Tang: new alleles called in both of a donor's files with the current settings (cur) but not with uneven reads left out (curev), by sequence (as compare.py)
import sys, json, os
sys.path.insert(0, '/tmp/dralph/alrm/af/real2')
os.environ['TAG'] = 'cur'
R = '/fh/fast/matsen_e/dralph/partis-germline-inference/real2/tang/'
src = open('/tmp/dralph/alrm/af/real2/compare.py').read().split('dirs = sys.argv[1:]')[0]
g = {}; exec(src, g)
for d in ['AG391', 'AG445', 'AG476', 'B10', 'B11', 'B12', 'B13', 'B14', 'B16', 'B17', 'B18', 'B19', 'B20', 'B21']:
    both = {}
    for t in ['cur', 'curev']:
        os.environ['TAG'] = t
        s = [g['final_sets'](R + d + k)['prototype'] for k in ['-naive', '-pass']]
        k0 = {g['key'](v) : n for n, v in s[0].items() if g['key'](v) not in g['dkeys']}; k1 = {g['key'](v) for v in s[1].values()}
        both[t] = {k : n for k, n in k0.items() if k in k1}
    for k, n in both['cur'].items():
        if k not in both['curev']: print(d, n)
