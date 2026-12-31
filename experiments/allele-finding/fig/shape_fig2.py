# Figure: what the new-allele search's single-position test (panels B-D) and group test (panel E) fit, on one simulated whole-repertoire run, at the current settings. shape_fig2.py <outfname>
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
fig = plt.figure(figsize=(13, 16.5)); gs = fig.add_gridspec(3, 2)
ax_a, ax_b, ax_c, ax_d, ax_e = [fig.add_subplot(p) for p in [gs[0, :], gs[1, 0], gs[1, 1], gs[2, 0], gs[2, 1]]]
hraw, hn = g['pooled_for'](XMAX)
hsm = g['isotonic'](hraw.copy(), hn)
xs = numpy.arange(XMAX + 1)
ax = ax_a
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
_, ih = panel(ax_b, GENE, hot, 'B. Single-position test: a hot spot, no allele there\n(%s position %d, base %s)' % (GENE, hot[0], hot[1]))
ax_b.text(0.03, 0.97, 'Low at x = 0, and rising with x the way the SHM part\ndoes.  rho comes out %.3f, LR %.1f: below\nthe single-position test\'s threshold of 3.' % (ih['rho'], ih['lr']), transform=ax_b.transAxes, va='top', fontsize=9)
_, ia = panel(ax_c, GENE, (68, 'A'), 'C. Single-position test: a new allele with one SNP\n(%s+68A)' % GENE)
ax_c.text(0.03, 0.97, 'High already at x = 0, and about as high at every x after.\nSHM alone can\'t start high, so rho = %.2f (LR %.0f) fits\nfar better.' % (ia['rho'], ia['lr']), transform=ax_c.transAxes, va='top', fontsize=9)
_, im = panel(ax_d, 'IGHV1-58*02', (48, 'A'), 'D. Single-position test: one SNP of a three-SNP allele\n(IGHV1-58*02+1T.48A.199T, tested at 48A)')
ax_d.text(0.03, 0.97, 'x still counts the allele\'s other two SNPs, so its reads have x >= 2.\nIts many reads with no SHM all land at x = 2, where the template has\nfew reads, so that point is high.  The fit starts rho at x = %d:\nrho = %.2f (LR %.0f).' % (im['jstart'], im['rho'], im['lr']), transform=ax_d.transAxes, va='top', fontsize=9)
# E: the group test on the same allele
def group_panel(ax, gene, S, title, min_n=10):
    s1, hx, _ = fit(gene)
    pdir, g['args'].plotdir = g['args'].plotdir, 'x'  # stage3() returns its curves only if this is set (it writes nothing itself)
    s3 = g['stage3'](S, reads_by_gene[gene], XMAX, s1, hx)
    g['args'].plotdir = pdir
    n, k = s3['n'], s3['k']
    xmax = int(max(x for x in range(len(n)) if n[x] >= min_n)) + 1
    f = k / numpy.maximum(n, 1); X = numpy.arange(xmax)
    ax.errorbar(X, f[:xmax], yerr=numpy.sqrt(f * (1 - f) / numpy.maximum(n, 1))[:xmax], fmt='o', color=C_DATA, ms=5, capsize=2, label='reads with all of the allele\'s bases (+- 1 s.e.)', zorder=5)
    for x in X:
        ax.annotate('%d' % n[x], (x, 0), xytext=(0, -2), textcoords='offset points', ha='center', va='top', fontsize=7, color='#666666')
    ax.plot(X, s3['p0'][:xmax], color=C_NULL, lw=2, label='SHM only (rho = 0): product of the positions\' SHM parts')
    ax.plot(X, s3['p1'][:xmax], color=C_ALT, lw=2, label='rho + (1 - rho) x SHM part: rho = %.2f at every x' % s3['rho'])
    ax.set_title(title, fontsize=11, loc='left')
    ax.set_xlabel('x = number of the read\'s V mutations outside the group   (grey numbers: reads at each x)', fontsize=9)
    ax.set_ylabel('fraction of reads with all of the group\'s bases')
    ax.set_ylim(ax_d.get_ylim()); ax.set_xlim(ax_d.get_xlim())
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), fontsize=8.5, ncol=1, frameon=False)
    print('group test %s %s: rho %.3f lr %.1f; x = 0: %d of %d reads have all; %d reads' % (gene, S, s3['rho'], s3['lr'], k[0], n[0], int(n.sum())))
    return s3
S3 = [(1, 'T'), (48, 'A'), (199, 'T')]
assert any(sorted(tuple(pb) for pb in a['snps']) == S3 for a in f8['genes']['IGHV1-58*02']['new'])
s3 = group_panel(ax_e, 'IGHV1-58*02', S3, 'E. Group test: all three SNPs of the same allele\n(IGHV1-58*02+1T.48A.199T)')
ax_e.text(0.03, 0.97, 'x leaves out all three SNPs, so the allele\'s reads with no SHM\nare at x = 0, along with the template\'s.  No x has mostly the\nallele\'s reads, and rho applies at every x: rho = %.2f (LR %.0f).' % (s3['rho'], s3['lr']), transform=ax_e.transAxes, va='top', fontsize=9)
for ax in fig.axes:
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False); ax.grid(alpha=0.25, lw=0.5)
plt.tight_layout()
plt.savefig(outfname, dpi=130)
