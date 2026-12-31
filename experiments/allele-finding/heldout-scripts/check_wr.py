# checks each held-out whole-repertoire recording has afrec-g.json (with reads) and allele-removal output
import glob, json, os, collections
H = '/fh/fast/matsen_e/dralph/partis-germline-inference-heldout/'
n = collections.Counter(); bad = []
for d in sorted(glob.glob(H + 'rep-*-vsearch-rec*/ratio/**/seed-*', recursive=True)):
    kind = d[len(H):].split('/')[0]
    f = d + '/afrec-g.json'
    try:
        r = json.load(open(f)); ok = len(r['reads']) > 0 and os.path.isdir(d + '/allele-removal')
    except Exception as e:
        ok = False
    n[(kind, ok)] += 1
    if not ok: bad.append(d)
for k in sorted(n): print(k, n[k])
print('total ok', sum(v for (k, ok), v in n.items() if ok), 'bad', len(bad))
for b in bad: print('BAD', b)
