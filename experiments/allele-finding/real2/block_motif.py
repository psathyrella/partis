# Briney: do the recurring blocks appear in reads of every gene, whatever its own germline bases? For each block (positions and bases), in each replicate,
# the fraction of low-SHM reads (at most 3 mutations outside the block) of all genes whose bases at the block's positions are the block's, counting only
# reads of genes that don't already have all of the block's bases, so every such read needed a change from its germline.
import sys, json, os, collections
blocks = ['221T.222T.231A.233G', '86C.87A.88G.90A.91G.92C', '84T.93T.95T.96G.97G.103A', '221C.222G.231T.233A', '254C.275T.276G']
blocks = [[(int(x[:-1]), x[-1]) for x in b.split('.')] for b in blocks]
print('replicate  ' + '  '.join('.'.join('%d%s' % pb for pb in b)[:22].ljust(22) for b in blocks))
for O in sys.argv[1:]:
    rec = json.load(open(O + '/afrec-g.json')); gl = json.load(open(O + '/glseqs.json'))
    out = []
    for B in blocks:
        n = k = 0; genes = collections.Counter()
        for g, nm, m in rec['reads'].values():
            s = gl.get(g)
            if s is None or any(p >= len(s) for p, _ in B) or all(s[p] == b for p, b in B): continue
            md = dict((p, b) for p, b in m)
            has = all(md.get(p, s[p]) == b for p, b in B)
            nB = sum(1 for p, b in B if p in md)
            if nm - nB > 3: continue
            n += 1; k += has
            if has: genes[g.split('*')[0]] += 1
        out.append('%5.2f%% %2dgenes' % (100. * k / max(n, 1), len(genes)))
    print('%-10s ' % os.path.basename(O)[-1] + '  '.join(o.ljust(22) for o in out))
