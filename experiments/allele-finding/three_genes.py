# The 3+ genes rule, the step after the neighbour test: in one sample, a final new allele is dropped when one of its SNPs (position, base) is also a SNP of
# final new alleles on 2 or more other genes (3+ genes in all, genes by name without the allele). A real allele changes one gene; the same SNP on several
# genes in one sample points at the reads (read errors at one position, chimeras, 5' bases that aren't the read's own). Simulation: drops 0 of 417 new
# alleles in the 192 whole-repertoire runs; with 2 genes it drops 18 true alleles there (checks/rule_thresholds.py).
# Final new alleles: those not re-added by the link and then removed by the neighbour test, and not a default-set allele (sequence less its last 12 bases).
# When every new allele of a gene is dropped and the template test had removed the template, the template is kept again (the reads need an allele).
# three_genes.py --infname <f8i1-*-t0.1.json> --outfname <json> --gl-seqs <glseqs.json> [--plotdir <dir>]
import argparse, json, collections, os
parser = argparse.ArgumentParser()
parser.add_argument('--infname', required=True)
parser.add_argument('--outfname', required=True)
parser.add_argument('--gl-seqs', required=True, help='the default germline set\'s sequences (glseqs.py)')
parser.add_argument('--min-genes', type=int, default=3)
parser.add_argument('--plotdir')
args = parser.parse_args()
pr = json.load(open(args.infname))
dkeys = set(s[:-12] for s in json.load(open(args.gl_seqs)).values())
def is_final(na):
    return na.get('relinked') not in pr.get('i1_remove', []) and na['seq'][:-12] not in dkeys
genes = collections.defaultdict(set)
for gfo in pr['genes'].values():
    for na in gfo['new']:
        if is_final(na):
            for pb in na['snps']: genes[tuple(pb)].add(na['template'].split('*')[0])
shared = set(pb for pb, gs in genes.items() if len(gs) >= args.min_genes)
dropped, restored = [], []
for g, gfo in pr['genes'].items():
    keep = []
    for na in gfo['new']:
        if is_final(na) and any(tuple(pb) in shared for pb in na['snps']):
            dropped.append({'gene' : g, 'template' : na['template'], 'snps' : na['snps']})
        else:
            keep.append(na)
    if len(keep) < len(gfo['new']) and len(keep) == 0 and not gfo['keep_template']:
        gfo['keep_template'] = True; restored.append(g)
    gfo['new'] = keep
pr['three_genes'] = {'min_genes' : args.min_genes, 'shared_snps' : sorted('%d%s' % pb for pb in shared), 'dropped' : dropped, 'templates_kept_again' : restored}
json.dump(pr, open(args.outfname, 'w'))
print('three_genes: %d SNPs on %d+ genes; dropped %d new alleles; %d templates kept again' % (len(shared), args.min_genes, len(dropped), len(restored)))
if args.plotdir:
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    os.makedirs(args.plotdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(10, 4.5))
    pbs = sorted(genes)
    for col, lab, sel in [('#52514e', 'kept', [pb for pb in pbs if pb not in shared]), ('#e34948', 'its new alleles dropped', [pb for pb in pbs if pb in shared])]:
        if sel: ax.scatter([pb[0] for pb in sel], [len(genes[pb]) for pb in sel], s=22, color=col, label=lab, zorder=3)
    ax.axhline(args.min_genes - 0.5, color='#a3a29b', ls='--', lw=1)
    ax.set_xlabel('V position of the SNP'); ax.set_ylabel('genes with a new allele with this SNP')
    ax.set_title('Each SNP of the final new alleles: how many genes have it (%d or more: dropped)' % args.min_genes, fontsize=10, loc='left')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False); ax.grid(alpha=0.25, lw=0.5); ax.legend(frameon=False, fontsize=9)
    plt.tight_layout(); plt.savefig(args.plotdir + '/three-genes.png', dpi=120); plt.close()
