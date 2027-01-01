# af1 (264 runs), missing / spurious summed at full size, 2,000 and 500 reads: the current settings (rep/af1-rec, score-li-kcpdhkgilevr[-n<N>].json) and
# the chosen P17 settings (af1-spans, score-m4ev[-n<N>]r.json), scored over the same window (score.py with $SCORE_AFREC). m4_af1.py
import json, glob, os
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
runs = sorted(os.path.dirname(f)[len(B + '/af1-spans/'):] for f in glob.glob(B + '/af1-spans/**/score.json', recursive=True))
print('| settings | full size | 2,000 reads | 500 reads |')
print('|---|---|---|---|')
for lab, fn in [('current (kcpdhkgilevr)', lambda r, s: ('/tmp/dralph/alrm/af/rep/af1-rec/%s/score-li-kcpdhkgilevr%s.json' % (r, s), 'f8i1-kcpdhkgilevr%s-t0.1' % s)),
                ('masking, 4-base 3\' margin (m4evr)', lambda r, s: ('%s/af1-spans/%s/score-m4ev%sr.json' % (B, r, s), 'f8i1-m4ev%sr-t0.1' % s)),
                ('m4evr, reads past the cysteine dropped (m4evcr)', lambda r, s: ('%s/af1-spans/%s/score-m4evc%sr.json' % (B, r, s), 'f8i1-m4evc%sr-t0.1' % s))] + \
               [('m4evcr, at least %d carriers (m4evmc%dcr)' % (N, N), lambda r, s, N=N: ('%s/af1-spans/%s/score-m4evmc%dc%sr.json' % (B, r, N, s), 'f8i1-m4evmc%dc%sr-t0.1' % (N, s))) for N in (10, 20, 30)]:
    cells = []
    for s in ['', '-n2000', '-n500']:
        m = sp = n = 0
        for r in runs:
            f, k = fn(r, s)
            if not os.path.exists(f): continue
            d = json.load(open(f)); m += len(d[k]['missing']); sp += len(d[k]['spurious']); n += 1
        cells.append('%d / %d (%d runs)' % (m, sp, n))
    print('| %s | %s |' % (lab, ' | '.join(cells)))
