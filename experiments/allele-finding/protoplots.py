# plots for the allele-finding new-allele search (levelfree-frozen8.py), the link (link.py) and the neighbour test (i1v2.py), written when --plotdir is set
import os, re, html
import numpy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def sanitize(name):
    return re.sub(r'[^A-Za-z0-9_.+-]', '_', name)

INDEX = {}  # plotdir -> [(section, path, caption)]

def _save(fig, plotdir, subdir, fname, section, caption):
    d = os.path.join(plotdir, subdir)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, sanitize(fname) + '.svg')
    fig.savefig(path, bbox_inches='tight')
    fig.savefig(path.replace('.svg', '-thumb.png'), bbox_inches='tight', dpi=32)  # small png for the index page
    plt.close(fig)
    INDEX.setdefault(plotdir, []).append((section, os.path.relpath(path, plotdir), caption))

def _textbox(ax, lines, loc='upper left'):
    x, ha = (0.03, 'left') if 'left' in loc else (0.97, 'right')
    y, va = (0.97, 'top') if 'upper' in loc else (0.03, 'bottom')
    ax.text(x, y, '\n'.join(lines), transform=ax.transAxes, fontsize=11, ha=ha, va=va, family='monospace', bbox=dict(boxstyle='round', facecolor='white', alpha=0.85))

def fraction_err(n, k):  # 68% binomial (Wilson) interval half-widths, for error bars
    n = numpy.asarray(n, float); k = numpy.asarray(k, float)
    f = numpy.where(n > 0, k / numpy.maximum(n, 1), 0.)
    z = 1.
    den = 1 + z * z / numpy.maximum(n, 1)
    c = (f + z * z / (2 * numpy.maximum(n, 1))) / den
    h = z * numpy.sqrt(f * (1 - f) / numpy.maximum(n, 1) + z * z / (4 * numpy.maximum(n, 1) ** 2)) / den
    lo, hi = numpy.maximum(c - h, 0), numpy.minimum(c + h, 1)
    return f, numpy.where(n > 0, numpy.maximum(f - lo, 0), 0), numpy.where(n > 0, numpy.maximum(hi - f, 0), 0)

def _panels(title):  # fraction (top), reads per x (bottom), and a text column on the right
    fig = plt.figure(figsize=(12, 6))
    gs = fig.add_gridspec(2, 2, height_ratios=[3, 1], width_ratios=[3, 1.25], hspace=0.08, wspace=0.05)
    ax, axn, axt = fig.add_subplot(gs[0, 0]), None, fig.add_subplot(gs[:, 1])
    axn = fig.add_subplot(gs[1, 0], sharex=ax)
    axt.axis('off')
    fig.suptitle(title, fontsize=12)
    return fig, ax, axn, axt

def _reads_panel(axn, n, label):
    x = numpy.arange(len(n))
    axn.bar(x, n, color='grey', alpha=0.6)
    for xi in x:
        if n[xi] > 0:
            axn.text(xi, n[xi], '%d' % n[xi], ha='center', va='bottom', fontsize=7)
    axn.set_ylabel(label, fontsize=9)
    axn.set_xlabel('x: V mutations in the read, outside the tested position(s)')
    axn.set_ylim(0, 1.25 * max(1, max(n)))

def _text(axt, lines):
    axt.text(0.02, 0.98, '\n'.join(lines), transform=axt.transAxes, fontsize=10, ha='left', va='top', family='monospace', wrap=True)

def h_plot(plotdir, gene, hx_raw, hx, nreads, tag='', ttag=''):  # the gene's shared SHM shape
    fig, ax, axn, axt = _panels('%s: %sshared SHM shape h(x)' % (gene, ttag))
    x = numpy.arange(len(hx))
    ax.plot(x, hx_raw, 'o', color='grey', label='measured')
    ax.plot(x, hx, '-', color='black', lw=2, label='used in the fits')
    ax.set_ylabel('h(x)')
    ax.legend(loc='upper left', fontsize=9)
    plt.setp(ax.get_xticklabels(), visible=False)
    _reads_panel(axn, nreads, 'reads')
    _text(axt, ['h(x): the fraction of V positions', 'mutated in reads with x other', 'mutations, divided by 3 (a position', 'can mutate to 3 bases), leaving out', 'the most mutated 1% of (position,', 'base) pairs (new alleles). One curve', 'for the whole gene; with --pooled-h,', 'for the whole repertoire.', '', 'Used in the fits: its non-decreasing', 'fit weighted by reads (--smooth-h),', 'otherwise as measured.', '', 'Each position\'s SHM-only rate is', '1 - exp(-w h(x)), with its own w.'])
    _save(fig, plotdir, sanitize(gene), tag + 'h-x', gene, ttag + 'shared SHM shape h(x), and reads at each mutation count')

def fit_plot(plotdir, subdir, fname, section, title, n, k, p_null, p_alt, lines, verdict, ylabel, caption, null_label='SHM only (rho = 0)', alt_label='new-allele share rho, plus SHM'):
    # observed fraction against x, with the null and alternative fits
    fig, ax, axn, axt = _panels(title)
    n = numpy.asarray(n); x = numpy.arange(len(n))
    f, elo, ehi = fraction_err(n, k)
    keep = n > 0
    ax.errorbar(x[keep], f[keep], yerr=[elo[keep], ehi[keep]], fmt='o', color='black', ms=6, capsize=2, label='observed (68% interval)')
    ax.plot(x, p_null, '--', color='tab:blue', lw=2, label=null_label)
    if p_alt is not None:
        ax.plot(x, p_alt, '-', color='tab:red', lw=2, label=alt_label)
    ax.set_ylabel(ylabel)
    ax.set_ylim(-0.02, 1.02)
    ax.legend(loc='best', fontsize=9)
    plt.setp(ax.get_xticklabels(), visible=False)
    _reads_panel(axn, n, 'reads')
    _text(axt, lines + ['', verdict])
    _save(fig, plotdir, subdir, fname, section, caption)

def profile_plot(plotdir, subdir, fname, section, title, rgrid, dnll, rho_hat, rho_up, bound, caption):  # the neighbour test: profile likelihood of rho
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(rgrid, 2 * numpy.asarray(dnll), '-', color='black', lw=2, label='2 x (negative log likelihood - minimum)')
    ax.axhline(3.84, ls=':', color='grey', label='3.84 (95% bound)')
    ax.axvline(rho_up, ls='--', color='tab:red', label='95%% upper bound on rho: %.3f' % rho_up)
    ax.axvline(bound, ls='-', color='tab:green', alpha=0.6, label='b = %.2f: removed if the upper bound is below this' % bound)
    ax.axvline(rho_hat, ls='-', color='tab:blue', alpha=0.4, label='best rho %.3f' % rho_hat)
    ax.set_xlabel('rho: share of the pooled reads with these bases from their germline')
    ax.set_ylabel('2 x delta negative log likelihood')
    ax.set_ylim(0, max(10, 1.1 * min(50, max(2 * numpy.asarray(dnll)))))
    ax.set_xlim(0, min(1, max(0.3, 1.5 * rho_up)))
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=9, loc='upper right')
    _save(fig, plotdir, subdir, fname, section, caption)

def collapse_plot(plotdir, group_sizes, used_sizes, label):  # clone collapse: group sizes and reads used per group
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    mx = max(max(group_sizes), 1)
    bins = numpy.arange(1, min(mx, 60) + 2) - 0.5
    axes[0].hist(numpy.minimum(group_sizes, 60), bins=bins, color='grey')
    axes[0].set_xlabel('reads in the group (60 = 60 or more)'); axes[0].set_ylabel('groups'); axes[0].set_yscale('log')
    axes[0].set_title('clone collapse groups: %d groups, %d reads' % (len(group_sizes), sum(group_sizes)), fontsize=11)
    axes[1].scatter(group_sizes, used_sizes, s=6, alpha=0.3, color='black')
    axes[1].plot([1, mx], [1, mx], ':', color='grey', label='all reads used')
    axes[1].set_xscale('log'); axes[1].set_yscale('log')
    axes[1].set_xlabel('reads in the group'); axes[1].set_ylabel('reads used'); axes[1].legend(fontsize=9)
    axes[1].set_title('reads used per group (%s): %d of %d' % (label, sum(used_sizes), sum(group_sizes)), fontsize=11)
    _save(fig, plotdir, 'collapse', 'collapse', 'clone collapse', 'clone collapse: group sizes, and reads used per group (%s)' % label)

PLOT_ORDER = ['h-x', 'stage3', 'template-test', 'stage1', 'vs-', 'collapse']  # within a page: h(x), then the decisions, then single-position test
def _order(path):  # by round (file names start 'roundN-'), then kind of plot
    base = os.path.basename(path)
    m = re.match(r'round(\d+)-(.*)', base)
    rnd, rest = (int(m.group(1)), m.group(2)) if m else (0, base)
    return rnd, next((i for i, p in enumerate(PLOT_ORDER) if rest.startswith(p)), len(PLOT_ORDER)), rest

def _is_decision(path):
    rest = re.sub(r'^round\d+-', '', os.path.basename(path))
    return not (rest.startswith('h-x') or rest.startswith('stage1') or rest.endswith('-profile.svg'))

def write_index(plotdir, title, intro, summaries=None):
    # top page: one table row per section (template, or tested allele), with a short summary, sections with a decision first;
    # each section's plots on its own page (<section dir>/index.html), so no page holds more than one section's plots
    items = INDEX.get(plotdir, [])
    summaries = summaries or {}
    secs = []
    for s, _, _ in items:
        if s not in secs:
            secs.append(s)
    secs.sort(key=lambda s: (-summaries.get(s, (0, ''))[0], s))
    def page(s):
        return 'pages/%s.html' % sanitize(s)
    os.makedirs(os.path.join(plotdir, 'pages'), exist_ok=True)
    head = '<html><head><meta charset="utf-8"><title>%s</title></head><body style="font-family:sans-serif;max-width:1300px">\n'
    with open(os.path.join(plotdir, 'index.html'), 'w') as f:
        f.write(head % html.escape(title) + '<h1>%s</h1>\n<p>%s</p>\n<p>Thumbnails: the decision plots (group test, template test, link tests, the neighbour test fits); click one for the full plot, or the name for every plot of that section.</p>\n<table border="1" cellpadding="4" style="border-collapse:collapse">\n<tr><th>section</th><th>result</th><th>decision plots</th></tr>\n' % (html.escape(title), intro))
        for s in secs:
            n = sum(1 for s2, _, _ in items if s2 == s)
            thumbs = ''.join('<a href="%s"><img src="%s" height="140" loading="lazy" title="%s"></a> ' % (path, path.replace('.svg', '-thumb.png'), html.escape(cap))
                             for _, path, cap in sorted([it for it in items if it[0] == s and _is_decision(it[1])], key=lambda it: _order(it[1])))
            f.write('<tr><td><a href="%s">%s</a><br><small>%d plots</small></td><td>%s</td><td>%s</td></tr>\n' % (page(s), html.escape(s), n, html.escape(summaries.get(s, (0, ''))[1]), thumbs))
        f.write('</table></body></html>\n')
    for s in secs:
        with open(os.path.join(plotdir, page(s)), 'w') as f:
            f.write(head % html.escape(s) + '<p><a href="../index.html">back to the index</a></p><h1>%s</h1>\n<p>%s</p>\n' % (html.escape(s), html.escape(summaries.get(s, (0, ''))[1])))
            for _, path, cap in sorted([it for it in items if it[0] == s], key=lambda it: _order(it[1])):
                f.write('<div style="margin:8px 0"><img src="../%s" width="1100" loading="lazy"><br><small>%s</small></div>\n' % (path, html.escape(cap)))
            f.write('</body></html>\n')
