# af1 after the link and after the neighbour test (score-li-<tag>[-n<N>].json from af1_li.sh), missing / spurious summed over runs, by size, and by scenario
# af1_li_table.py <tag> ...   (root: AF1_ROOT, default rep/af1)
import json, glob, os, sys, collections
root = os.environ.get('AF1_ROOT', '/tmp/dralph/alrm/af/rep/af1')
dirs = sorted(os.path.dirname(f) for f in glob.glob(root + '/**/score.json', recursive=True))
sizes = [('full size', ''), ('2,000 reads', '-n2000'), ('500 reads', '-n500')]
print('af1, link + the neighbour test (missing / spurious summed over runs; runs in parentheses):')
print('| variant | step | ' + ' | '.join(s for s, _ in sizes) + ' |')
for tag in sys.argv[1:]:
    for step, key in [('link', 'f8smlink-%s%s'), ('neighbour test', 'f8i1-%s%s-t0.1')]:
        cells = []
        for _, sfx in sizes:
            m = s = n = 0
            for O in dirs:
                f = O + '/score-li-%s%s.json' % (tag, sfx)
                if not os.path.exists(f): continue
                r = json.load(open(f))[key % (tag, sfx)]; n += 1
                m += len(r['missing']); s += len(r['spurious'])
            cells.append('%d / %d (%d)' % (m, s, n))
        print('| %s | %s | %s |' % (tag, step, ' | '.join(cells)))
print('\nby scenario, after the neighbour test, full size:')
for tag in sys.argv[1:]:
    c = collections.defaultdict(lambda : [0, 0])
    for O in dirs:
        f = O + '/score-li-%s.json' % tag
        if not os.path.exists(f): continue
        r = json.load(open(f))['f8i1-%s-t0.1' % tag]; sc = O.split('/af1')[1].split('/')[1]
        c[sc][0] += len(r['missing']); c[sc][1] += len(r['spurious'])
    print('  %s: %s' % (tag, ', '.join('%s %d / %d' % (k, v[0], v[1]) for k, v in sorted(c.items()))))
