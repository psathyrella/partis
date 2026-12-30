# Figure: what the prototype's stage-1 fit does, on real positions. shape_fig.py <outfname>
import sys, json, collections, numpy
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
outfname = sys.argv[1]
def load(afrec, glseqs, gene):
    sys.argv = ['x', '--afrec', afrec, '--gl-seqs', glseqs, '--only-chosen', '--max-n-mutes', '23']
    g = {'__name__' : 'lf'}
    exec(open('/tmp/dralph/alrm/af/levelfree-frozen7.py').read().split("all_groups = []")[0], g)
    rec = json.load(open(afrec)); chosen = set(rec['chosen'])
    reads = [(n, frozenset((p, b) for p, b in m)) for u, (gg, n, m) in rec['reads'].items() if gg == gene and u in chosen and n <= 23]
    s1, hx = g['stage1'](reads, 23)
    return g, reads, s1, hx
def bins(reads, pb):
    n, k = numpy.zeros(24), numpy.zeros(24)
    for nm, m in reads:
        c = pb in m
        x = nm - (1 if c else 0)
        n[x] += 1; k[x] += c
    return n, k
C_DATA, C_NULL, C_ALT, C_FREE = '#222222', '#2b6cb0', '#d97706', '#7c3aed'
fig, axes = plt.subplots(2, 2, figsize=(13, 11))
R = '/tmp/dralph/alrm/af/real/'
gA, readsA, s1A, hxA = load(R + 'rubelt-1A-memory/afrec.json', R + 'rubelt-1A-memory/glseqs.json', 'IGHV4-39*07')
xs = numpy.arange(24)
# A: the shared curve and w
ax = axes[0, 0]
for w, ls in [(5, ':'), (10, '-'), (20, '--'), (40, '-.')]:
    ax.plot(xs[:11], 1 - numpy.exp(-w * hxA[:11]), color=C_NULL, ls=ls, lw=2, label='w = %g' % w)
ax.set_title('A. The SHM part: one curve for the whole gene, scaled by w\n(IGHV4-39*07, Rubelt 1A memory)', fontsize=11, loc='left')
ax.set_xlabel('x = number of the read\'s other V mutations'); ax.set_ylabel('fraction of reads with base b at position p')
ax.text(0.03, 0.97, 'h(x) = the fraction of V positions mutated in reads with x\nother mutations, divided by 3 (a position can mutate to 3\nbases), leaving out the most mutated 1% of (position, base)\npairs.  One curve for the whole gene.  SHM part = 1 - exp(-w h(x)).\n\nw moves the whole curve up or down: a hot spot gets a large w.\nIt can\'t change the shape: every curve starts near 0 at\nx = 0 and has the same ups and downs (h(x) is noisy where\nfew reads have that many mutations).', transform=ax.transAxes, va='top', fontsize=9)
ax.legend(loc='center right', fontsize=9); ax.set_ylim(0, 0.45)
def panel(ax, reads, s1, hx, pb, title, free=False, min_n=20):
    n, k = bins(reads, pb)
    xmax = int(max(x for x in range(24) if n[x] >= min_n)) + 1
    f = k / numpy.maximum(n, 1)
    err = numpy.sqrt(f * (1 - f) / numpy.maximum(n, 1))
    X = numpy.arange(xmax)
    ax.errorbar(X, f[:xmax], yerr=err[:xmax], fmt='o', color=C_DATA, ms=5, capsize=2, label='data (fraction of reads with b at p, +- 1 s.e.)', zorder=5)
    for x in X:
        ax.annotate('%d' % n[x], (x, 0), xytext=(0, -2), textcoords='offset points', ha='center', va='top', fontsize=7, color='#666666')
    i = s1[pb]
    null = 1 - numpy.exp(-i['w0'] * hx[:xmax])
    ax.plot(X, null, color=C_NULL, lw=2, label='SHM only: best w, rho = 0')
    step = (X >= i['jstart']).astype(float)
    alt = i['rho'] * step + (1 - i['rho'] * step) * (1 - numpy.exp(-i['w1'] * hx[:xmax]))
    ax.plot(X, alt, color=C_ALT, lw=2, label='rho + (1 - rho) x SHM part: rho = %.2f, best w' % i['rho'])
    ax.axhline(i['rho'], color=C_ALT, lw=1, ls=':')
    if free:  # SHM part free at x = 1..3 (it would fit the data there), 0 at x = 0, the shared shape with the null w beyond
        fr = null.copy(); fr[0] = 0.; fr[1:4] = f[1:4]
        ax.plot(X, fr, color=C_FREE, lw=2, ls='--', label='SHM part free at x = 1-3, rho = 0')
    ax.set_title(title, fontsize=11, loc='left')
    ax.set_xlabel('x = number of the read\'s other V mutations   (grey numbers: reads at each x)', fontsize=9)
    ax.set_ylabel('fraction of reads with base b at position p')
    ax.set_ylim(bottom=-0.05 * max(f[:xmax].max(), 0.1))
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), fontsize=8.5, ncol=2, frameon=False)
    return n, f
n96, f96 = panel(axes[0, 1], readsA, s1A, hxA, (96, 'G'), 'B. A hot spot that levels off, no allele there\n(IGHV4-39*07 position 96, base G; Rubelt 1A memory)')
axes[0, 1].text(0.03, 0.97, 'Rises from 0.04 at x = 0 to 0.18 at x = 2, then stays at\n0.09-0.26 up to x = 10 ("levels off").  The blue curve, the\nshared shape, rises more slowly and misses x = 2-4.  Orange\nfits better with rho = 0.10, so a false rho comes out.\nThe fit uses rho = 0 at x = 0 and rho from x = 1 on (a\nmulti-SNP allele\'s reads carry its other SNPs), so x = 0\ndoesn\'t count.', transform=axes[0, 1].transAxes, va='top', fontsize=9)
gN, readsN, s1N, hxN = load(R + 'rubelt-1A-naive/afrec.json', R + 'rubelt-1A-naive/glseqs.json', 'IGHV4-38-2*02')
panel(axes[1, 0], readsN, s1N, hxN, (266, 'G'), 'C. A real allele\n(IGHV4-38-2*02 position 266, base G; Rubelt 1A naive)', min_n=8)
axes[1, 0].text(0.03, 0.97, 'High already at x = 0 (0.36), and 0.4-0.7 at every x after.\nThe SHM-only curve (blue) can\'t start high, so rho = 0.44\nfits far better.', transform=axes[1, 0].transAxes, va='top', fontsize=9)
panel(axes[1, 1], readsA, s1A, hxA, (96, 'G'), 'D. Freeing the first few bins of the SHM part\n(same data as B)', free=True)
axes[1, 1].text(0.03, 0.97, 'If the SHM part may take any value at x = 1-3 (purple),\nit fits those bins with rho = 0, and the false rho goes.\nWhat still separates an allele is x = 0, which SHM can\'t\nraise: here %d reads, %d of them with G; an allele with\nrho = 0.1 would give about %d.' % (n96[0], round(n96[0] * f96[0]), round(0.1 * n96[0])), transform=axes[1, 1].transAxes, va='top', fontsize=9)
for ax in axes.flat:
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False); ax.grid(alpha=0.25, lw=0.5)
plt.tight_layout()
plt.savefig(outfname, dpi=130)
for pb, s in [((96, 'G'), s1A)]:
    print(pb, s[pb])
print('266G', s1N[(266, 'G')])
