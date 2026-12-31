# Figure: what the new-allele search's single-position test fits, on one simulated whole-repertoire run, at the current settings. shape_fig2.py <outfname>
# (replaces shape_fig.py, which used Rubelt reads and frozen7)
import sys, json, numpy
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
outfname = sys.argv[1]
O = '/fh/fast/matsen_e/dralph/partis-germline-inference/rep-e2e-vsearch-rec/ratio/template-kept/mm-1/seed-1'
XMAX = 23
sys.argv = ['x', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', str(XMAX),
            '--keep-clone-reads', '--stage3-null-w0', '--pooled-h', '--max-w', '50', '--min-lr-candidate', '3', '--cross-closest', '--drop-top-bins',
            '--keep-snp-changes', '--smooth-h', '--consensus-extend']
g = {'__name__' : 'lf'}
exec(open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read().split("all_groups = []")[0], g)
f8 = json.load(open(O + '/f8-sm-kcpdhkgil.json'))  # the new-allele search's output at the current settings: its pooled h(x)
g['POOLED_H'].update({k : numpy.array(v) for k, v in f8['pooled_h'].items()})
reads_by_gene = g['load_reads']()
def fit(gene):
    tseq = g['glseqs'][gene]
    s1, hx = g['stage1'](reads_by_gene[gene], XMAX, tseq=tseq)
    nk, _, _ = g['raw_h'](reads_by_gene[gene], XMAX, L=len(tseq))
    return s1, hx, nk
C_DATA, C_NULL, C_ALT = '#222222', '#2b6cb0', '#d97706'
fig, axes = plt.subplots(2, 2, figsize=(13, 11))
hraw, hn = g['pooled_for'](XMAX)
hsm = g['isotonic'](hraw.copy(), hn)
xs = numpy.arange(XMAX + 1)
ax = axes[0, 0]
ax.plot(xs[hn > 0], hraw[hn > 0], 'o', color='#888888', ms=4, label='pooled h(x), measured')  # x with no reads counted toward h(x) (--drop-top-bins) left out
ax.plot(xs, hsm, color='#888888', lw=1.5, label='pooled h(x), smoothed (used in the fit)')
for w, ls in [(2, ':'), (5, '-'), (10, '--'), (20, '-.')]:
    ax.plot(xs, (1 - numpy.exp(-w * hsm)), color=C_NULL, ls=ls, lw=2, label='SHM part, w = %g' % w)
ax.set_title('A. The SHM part: one curve h(x) for the whole repertoire, scaled by w', fontsize=11, loc='left')
ax.set_xlabel('x = number of the read\'s other V mutations'); ax.set_ylabel('fraction of reads with base b at position p')
ax.legend(loc='upper left', fontsize=9, frameon=False)
def panel(ax, gene, pb, title, min_n=10):
    s1, hx, nk = fit(gene)
    n, k = nk[pb]
    xmax = int(max(x for x in range(len(n)) if n[x] >= min_n)) + 1
    f = k / numpy.maximum(n, 1)
    err = numpy.sqrt(f * (1 - f) / numpy.maximum(n, 1))
    X = numpy.arange(xmax)
    ax.errorbar(X, f[:xmax], yerr=err[:xmax], fmt='o', color=C_DATA, ms=5, capsize=2, label='reads with b at p (+- 1 s.e.)', zorder=5)
    for x in X:
        ax.annotate('%d' % n[x], (x, 0), xytext=(0, -2), textcoords='offset points', ha='center', va='top', fontsize=7, color='#666666')
    i = s1[pb]
    null = 1 - numpy.exp(-i['w0'] * hx[:xmax])
    ax.plot(X, null, color=C_NULL, lw=2, label='SHM only (rho = 0): w = %.1f' % i['w0'])
    step = (X >= i['jstart']).astype(float)
    alt = i['rho'] * step + (1 - i['rho'] * step) * (1 - numpy.exp(-i['w1'] * hx[:xmax]))
    ax.plot(X, alt, color=C_ALT, lw=2, label='rho + (1 - rho) x SHM part: rho = %.2f from x = %d, w = %.1f' % (i['rho'], i['jstart'], i['w1']))
    ax.set_title(title, fontsize=11, loc='left')
    ax.set_xlabel('x = number of the read\'s other V mutations   (grey numbers: reads at each x)', fontsize=9)
    ax.set_ylabel('fraction of reads with base b at position p')
    ax.set_ylim(-0.05 * max(f[:xmax].max(), 0.1), 1.4 * max(f[:xmax].max(), alt.max()))  # room for the text above the data
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), fontsize=8.5, ncol=1, frameon=False)
    print('%s %d%s: %s, %d reads' % (gene, pb[0], pb[1], {kk : round(v, 3) for kk, v in i.items()}, int(n.sum())))
    return s1, i
# B: the (position, base) on IGHV7-4-1*01 with the largest SHM-only w that isn't a new allele's base, among those with >= 30 carriers
GENE = 'IGHV7-4-1*01'
s1, _, _ = fit(GENE)
snps = set((p, b) for a in f8['genes'][GENE]['new'] for p, b in a['snps'])
hot = max((pb for pb in s1 if pb not in snps and s1[pb]['count'] >= 30), key=lambda pb: s1[pb]['w0'])
_, ih = panel(axes[0, 1], GENE, hot, 'B. A hot spot, no allele there\n(%s position %d, base %s)' % (GENE, hot[0], hot[1]))
axes[0, 1].text(0.03, 0.97, 'Low at x = 0, and rising with x the way the SHM part\ndoes.  rho comes out %.3f, LR %.1f: well below\nthe single-position test\'s threshold of 3.' % (ih['rho'], ih['lr']), transform=axes[0, 1].transAxes, va='top', fontsize=9)
_, ia = panel(axes[1, 0], GENE, (68, 'A'), 'C. A new allele with one SNP\n(%s+68A)' % GENE)
axes[1, 0].text(0.03, 0.97, 'High already at x = 0, and about as high at every x after.\nSHM alone can\'t start high, so rho = %.2f (LR %.0f) fits\nfar better.' % (ia['rho'], ia['lr']), transform=axes[1, 0].transAxes, va='top', fontsize=9)
_, im = panel(axes[1, 1], 'IGHV1-58*02', (48, 'A'), 'D. One SNP of a three-SNP allele\n(IGHV1-58*02+1T.48A.199T, tested at 48A)')
axes[1, 1].text(0.03, 0.97, 'The allele\'s reads also carry its other two SNPs, so with\n48A left out they have x >= 2.  The fit lets rho start at\nany x up to the largest allowed number of SNPs - 1; here\nit picks x = %d, rho = %.2f (LR %.0f).' % (im['jstart'], im['rho'], im['lr']), transform=axes[1, 1].transAxes, va='top', fontsize=9)
for ax in axes.flat:
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False); ax.grid(alpha=0.25, lw=0.5)
plt.tight_layout()
plt.savefig(outfname, dpi=130)
