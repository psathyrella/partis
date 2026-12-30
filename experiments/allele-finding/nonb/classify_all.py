# classify2.py <tag> on all 192 #500 runs (12 at a time), then count the spurious alleles by why they survived, by sample kind / size / multiplier
# classify_all.py <tag>  -> nonb/all-<tag>.jsonl and a table
import sys, json, subprocess, collections, re
from concurrent.futures import ThreadPoolExecutor
tag = sys.argv[1]
import os
dirs = [l.strip() for l in open(os.environ.get('WR_DIRS', '/tmp/dralph/alrm/af/ratio-dirs.txt'))]
def one(O):
    return subprocess.run([sys.executable, '/tmp/dralph/alrm/af/nonb/classify2.py', tag, O], capture_output=True, text=True).stdout
with ThreadPoolExecutor(12) as ex:
    out = ''.join(ex.map(one, dirs))
open('/tmp/dralph/alrm/af/nonb/all-%s.jsonl' % tag, 'w').write(out)
rows = [json.loads(l) for l in out.splitlines() if l.strip()]
def kind(O):
    return ('clonal ' if '/rep-clonal' in O else 'singleton ') + ('real-set' if 'base10' in O else 'generated-set')
def why(r):
    return re.sub(r' \(min rho_up .*\)', '', r['why'])
c = collections.Counter(why(r) for r in rows)
print('%d spurious alleles (%s)' % (len(rows), tag))
for w, n in c.most_common():
    print('  %4d  %s' % (n, w))
print('\nby multiplier (kept by removal only):')
mm = collections.Counter((re.search(r'/mm-([\d.]+)/', r['O']).group(1), why(r)) for r in rows if why(r) != 'added by finder')
for m in ['0.15', '0.35', '1', '2']:
    print('  mm %-4s %s' % (m, ', '.join('%s %d' % (w, mm[(m, w)]) for w in [x for x, _ in c.most_common()] if mm[(m, w)])))
print('\nby kind:')
kk = collections.Counter((kind(r['O']), why(r)) for r in rows)
for k in sorted(set(kind(r['O']) for r in rows)):
    print('  %-24s %s' % (k, ', '.join('%s %d' % (w, kk[(k, w)]) for w in [x for x, _ in c.most_common()] if kk[(k, w)])))
tested = [r for r in rows if r['why'].startswith('kept, tested')]
rh = [float(re.search(r'rho_up ([\d.]+)', r['why']).group(1)) for r in tested]
print('\ntested by I1, min upper bound on rho: <0.15 %d, 0.15-0.3 %d, 0.3-0.5 %d, >=0.5 %d' % (sum(x < 0.15 for x in rh), sum(0.15 <= x < 0.3 for x in rh), sum(0.3 <= x < 0.5 for x in rh), sum(x >= 0.5 for x in rh)))
print('reads (as allele finding counts them) of kept spurious: 0 %d, 1-9 %d, 10-49 %d, 50-199 %d, 200+ %d' % tuple(sum(lo <= r['n_reads'] < hi for r in rows if why(r) != 'added by finder') for lo, hi in [(0, 1), (1, 10), (10, 50), (50, 200), (200, 10 ** 9)]))
