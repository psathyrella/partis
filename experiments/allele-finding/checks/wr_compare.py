# the 192 whole repertoires: missing / spurious summed over runs for each tag (score-<tag>.json, key f8i1-<tag>-t0.1), and the spurious alleles added by
# finding (not spurious in removal's set). wr_compare.py <tag> ... (e.g. kcpdhkgilevr m4evr m4evcr)
import sys, json, os, collections
dirs = open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt').read().split()
print('| tag | runs | missing / spurious (added by finding) |'); print('|---|---|---|')
for t in sys.argv[1:]:
    m = sp = add = n = 0
    for d in dirs:
        f = '%s/score-%s.json' % (d, t)
        if not os.path.exists(f) or os.path.getsize(f) == 0: continue
        x = json.load(open(f)); r = x['f8i1-%s-t0.1' % t]
        m += len(r['missing']); sp += len(r['spurious']); add += len(set(r['spurious']) - set(x['removal']['spurious'])); n += 1
    print('| %s | %d | %d / %d (%d) |' % (t, n, m, sp, add))
