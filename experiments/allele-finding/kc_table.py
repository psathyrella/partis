# keep every read (kc) vs not, on the new baseline (pooled h(x), w <= 50, stage 1 LR 3), the 192 #500 runs in the -vsearch-rec dirs:
# missing / spurious (spurious added by finding) after the neighbour test, by sample kind and size. kc_table.py [tagA tagB]
import json, glob, sys, collections
tA, tB = (sys.argv[1:3] if len(sys.argv) > 2 else ['phl3', 'kcphl3'])
dirs = [l.strip() for l in open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt')]
def kind(O):
    k = 'clonal' if '/rep-clonal' in O else 'singleton'
    k += ' real-set' if ('base10' in O) else ' generated-set'
    n = '2,000' if '-n2000' in O else '5,000' if '-n5000' in O else '20,000'
    return n, k
tot = collections.defaultdict(lambda : [0] * 7)
for O in dirs:
    r = tot[kind(O)]
    for i, t in enumerate([tA, tB]):
        try:
            j = json.load(open(O + '/score-%s.json' % t))
        except IOError:
            continue
        s = j['f8i1-%s-t0.1' % t]
        rs = set(j['removal']['spurious'])
        r[3 * i] += len(s['missing']); r[3 * i + 1] += len(s['spurious']); r[3 * i + 2] += len(set(s['spurious']) - rs)
    r[6] += j['n_sim']
print('| reads | kind | true alleles | %s | %s |' % (tA, tB))
T = [0] * 7
for (n, k), r in sorted(tot.items(), key=lambda x: (-int(x[0][0].replace(',', '')), x[0][1])):
    print('| %s | %s | %d | %d / %d (%d) | %d / %d (%d) |' % (n, k, r[6], *r[:6]))
    T = [a + b for a, b in zip(T, r)]
print('| all | | %d | %d / %d (%d) | %d / %d (%d) |' % (T[6], *T[:6]))
