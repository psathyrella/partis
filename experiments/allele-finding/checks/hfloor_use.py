# how often the 1e-6 minimum on h(x) applies with the plan's configuration (pooled h(x)): per run, the x bins where pooled h(x) (saved in
# f8-sm-kcxcph.json, before smoothing) is below 1e-6, and the share of reads in them; af1-rec and the 192 whole-repertoire runs
import json, glob, numpy, os
def summ(files, label):
    nb = nz = 0; rz = rt = 0.; runs_with = 0; xs = []
    for f in files:
        p = json.load(open(f))
        if 'pooled_h' not in p: continue
        h, n = numpy.array(p['pooled_h']['h']), numpy.array(p['pooled_h']['n'])
        z = (h < 1e-6) & (n > 0)
        nb += int((n > 0).sum()); nz += int(z.sum()); rz += n[z].sum(); rt += n.sum(); runs_with += bool(z.any())
        xs += list(numpy.where(z)[0])
    print('%s: %d runs; x bins with reads: %d, with pooled h(x) < 1e-6: %d (runs with any: %d); reads in those bins: %.0f of %.0f (%.4f%%); x values: %s' % (label, len(files), nb, nz, runs_with, rz, rt, 100 * rz / max(rt, 1), sorted(set(xs))[:20]))
summ([l.strip() + '/f8-sm-kcxcph.json' for l in open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt')], 'whole repertoires')
summ(sorted(glob.glob('/tmp/dralph/alrm/af/rep/af1-rec/**/f8-sm-kcxcph.json', recursive=True)), 'af1 (full size)')
