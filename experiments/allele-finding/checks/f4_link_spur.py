# af1 F4, full size: spurious alleles after the link (--link-closest, tag lc) that the prototype (phl3) didn't have, with the re-added allele's test
import json, glob, os
for O in sorted(os.path.dirname(f) for f in glob.glob('/tmp/dralph/alrm/af/rep/af1/F4/**/score-li-lc.json', recursive=True)):
    p = set(json.load(open(O + '/score-phl3.json'))['f8-sm-phl3']['spurious'])
    l = set(json.load(open(O + '/score-li-lc.json'))['f8smlink-lc']['spurious'])
    new = l - p
    if not new: continue
    lk = json.load(open(O + '/f8smlink-lc.json'))
    sim = json.load(open(O + '/score.json'))['sim']
    print(O.split('af1/')[1], 'sim:', sim)
    for g, gfo in lk['genes'].items():
        for na in gfo['new']:
            if 'relinked' in na:
                print('   re-added %s on %s: %s rho %.3f LR %.0f (template reads %d)' % (na['relinked'], g, ' '.join('%d%s' % tuple(pb) for pb in na['snps']), na['rho'], na['lr'], gfo['n_reads']))
    print('   proto new:', {g: [' '.join('%d%s' % tuple(pb) for pb in na['snps']) for na in gfo['new'] if 'relinked' not in na] for g, gfo in lk['genes'].items()})
