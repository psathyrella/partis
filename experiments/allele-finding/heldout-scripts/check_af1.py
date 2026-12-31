# checks each held-out af1 recording: afrec.json with reads and groups_all, and a score.json that parses
import glob, json, collections
H = '/fh/fast/matsen_e/dralph/partis-germline-inference-heldout/'
grid = [l.split()[0] for l in open(H + 'runs/af1/grid.txt') if l.strip()]
n = collections.Counter(); bad = []
for d in sorted(glob.glob(H + 'rep/af1-rec/**/seed-*', recursive=True)):
    try:
        r = json.load(open(d + '/afrec.json')); json.load(open(d + '/score.json'))
        ok = len(r['reads']) > 0 and 'groups_all' in r
    except Exception as e:
        ok = False
    n[ok] += 1
    if not ok: bad.append(d)
print('grid lines', len(grid), 'dirs ok', n[True], 'bad', n[False])
for b in bad: print('BAD', b)
print('CHECK-DONE')
