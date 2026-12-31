# Figure: how unevenly each read's V mutations are spread along V (Greenwood's statistic, checks/shm_scan.py, per-read values from $DUMP), per sample.
# A shuffled copy of a read keeps its number of V mutations and puts them at random positions, each chosen with probability proportional to how often it is
# mutated in the sample's reads of the same gene with a similar number of mutations. Each read's statistic is divided by the median of the shuffled copies of
# the sample's reads with the same number of mutations; the histogram of that ratio (log2) is drawn for each sample, over the shuffled copies' own (grey).
# shm_scan_fig.py <outfname>
import sys, json, collections, numpy, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
D = '/tmp/dralph/alrm/af/checks/scan'
SAMPLES = [('simulation (80 runs)', ['sim-clonal', 'sim-e2e', 'sim-base10'], '#52514e'),
           ('Briney 326780, replicates 1-6', ['briney-326780-%d' % i for i in range(1, 7)], '#2a78d6'),
           ('Gidoni, 10 subjects', ['gidoni'], '#eb6834'),
           ('Tang, naive files', ['tang-naive'], '#1baf7a'),
           ('Tang, other B-cell files', ['tang-pass'], '#eda100')]
MR = [(2, 10), (11, 23), (24, 80)]  # ranges of the number of V mutations
BINS = numpy.linspace(-1, 3, 41)
def ratios(lab):  # (read ratios, shuffled-copy ratios) by mutation range
    d = json.load(open('%s/dump-greenwood-%s.json' % (D, lab)))
    nul = collections.defaultdict(list)
    for n, s in d['null']: nul[n].append(s)
    med = {n : numpy.median(v) for n, v in nul.items()}
    obs, sh = collections.defaultdict(list), collections.defaultdict(list)
    for src, out in [(d['obs'], obs), (d['null'], sh)]:
        for n, s in src:
            for i, (lo, hi) in enumerate(MR):
                if lo <= n <= hi: out[i].append(numpy.log2(s / med[n]))
    return obs, sh
fig, axes = plt.subplots(2, len(MR), figsize=(16, 10), sharey='row')  # top row log y, bottom row linear y
allsh = collections.defaultdict(list)
for name, labs, col in SAMPLES:
    obs = collections.defaultdict(list)
    for lab in labs:
        if not os.path.exists('%s/dump-greenwood-%s.json' % (D, lab)): continue
        o, sh = ratios(lab)
        for i in o: obs[i] += o[i]
        for i in sh: allsh[i] += sh[i]
    for i in range(len(MR)):
        v = numpy.clip(obs[i], BINS[0], BINS[-1])
        if len(v) < 50: continue
        for r in range(2): axes[r, i].hist(v, bins=BINS, density=True, histtype='step', color=col, lw=2, label=name)
for r in range(2):
    for i, (lo, hi) in enumerate(MR):
        ax = axes[r, i]
        ax.hist(numpy.clip(allsh[i], BINS[0], BINS[-1]), bins=BINS, density=True, color='#d6d5cf', zorder=0, label='shuffled copies (all samples)')
        if r == 0: ax.set_yscale('log'); ax.set_ylim(1e-4, 3)
        ax.set_title('reads with %d-%d V mutations%s' % (lo, hi, ', log scale' if r == 0 else ', linear scale'), fontsize=10, loc='left')
        ax.set_xlabel('log2(read\'s Greenwood statistic / median Greenwood statistic\nof shuffled copies with the same number of mutations)')
        ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False); ax.grid(alpha=0.25, lw=0.5)
    axes[r, 0].set_ylabel('reads (density)')
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc='lower center', ncol=3, frameon=False, fontsize=10, bbox_to_anchor=(0.5, -0.01))
fig.suptitle('How unevenly each read\'s V mutations are spread along V (Greenwood\'s statistic), against shuffled copies with the same number of mutations placed with the sample\'s mutation rate at each position\n(right = more uneven; values above 3 are put in the last bin)', fontsize=11, x=0.01, ha='left')
plt.tight_layout(rect=(0, 0.06, 1, 0.95))
plt.savefig(sys.argv[1], dpi=130)
