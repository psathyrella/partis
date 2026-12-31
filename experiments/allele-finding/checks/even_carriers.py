# How many of each new allele's carriers checks/even_filter.py left out (afrec-even.json), against the share of all reads it left out.
# Carriers: reads of the template with all the allele's SNPs. Calls: the prototype's at the current settings before the filter (real samples
# f8i1-cur-t0.1.json, simulation f8i1-kcpdhkgil-t0.1.json, with truth from the simulated set). even_carriers.py <label> <dir list file> ...
import sys, json, os, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
def simdir(O):
    if '/rep-clonal' in O: return B + '/runs/clonal/' + O.split('-vsearch-rec')[1].split('/', 2)[2] + '/germlines/simulation'
    if '/rep-e2e' in O: return B + '/runs/e2e/ratio/' + O.split('-vsearch-rec')[1].split('/', 2)[2] + '/germlines/simulation'
    if '/rep-base10' in O: return B + '/runs/base10/' + O.split('-vsearch-rec')[1].split('/', 2)[2] + '/germlines/simulation'
    return None
print('| samples | alleles | carriers | carriers left out | all reads left out | alleles with >= 10% of carriers left out | with >= 50% |')
print('|---|---|---|---|---|---|---|')
args = sys.argv[1:]
for lab, lf in zip(args[::2], args[1::2]):
    tot = collections.Counter(); big = []
    for O in [l.strip() for l in open(lf) if l.strip()]:
        if not os.path.exists(O + '/afrec-even.json'): continue
        ev = json.load(open(O + '/afrec-even.json')); drop = set(ev['even_filter']['left_out'])
        rec = json.load(open(O + '/afrec-g.json')); reads = rec['reads']
        cf = O + '/f8i1-cur-t0.1.json' if os.path.exists(O + '/f8i1-cur-t0.1.json') else O + '/f8i1-kcpdhkgil-t0.1.json'
        pr = json.load(open(cf)); sd = simdir(O)
        sim = None if sd is None else set(s[:-12] for s in glutils.read_glfo(sd, 'igh')['seqs']['v'].values())
        tot['reads'] += len(reads); tot['dropped'] += len(drop & set(reads))
        for gfo in pr['genes'].values():
            for na in gfo['new']:
                if na.get('relinked') in pr.get('i1_remove', []): continue
                snps = set(tuple(s) for s in na['snps'])
                car = [u for u, (g, _, m) in reads.items() if g == na['template'] and snps <= set(tuple(x) for x in m)]
                if not car: continue
                k = sum(u in drop for u in car); tr = '' if sim is None else (' true' if na['seq'][:-12] in sim else ' spurious')
                key = lab + tr
                tot[key + ' alleles'] += 1; tot[key + ' carriers'] += len(car); tot[key + ' cdrop'] += k
                tot[key + ' a10'] += k >= 0.1 * len(car); tot[key + ' a50'] += k >= 0.5 * len(car)
                if k >= 0.1 * len(car): big.append((os.path.basename(O), na['template'], ' '.join('%d%s' % s for s in sorted(snps)), k, len(car), tr))
    for key in sorted(set(k.rsplit(' ', 1)[0] for k in tot if k.endswith(' alleles'))):
        print('| %s | %d | %d | %.4f | %.4f | %d | %d |' % (key, tot[key + ' alleles'], tot[key + ' carriers'], tot[key + ' cdrop'] / max(tot[key + ' carriers'], 1), tot['dropped'] / max(tot['reads'], 1), tot[key + ' a10'], tot[key + ' a50']))
    for b in big[:15]: print('    %s %s %s: %d of %d carriers left out%s' % b)
