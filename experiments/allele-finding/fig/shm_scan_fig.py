# Figure: how uneven each read's mutations are along V, for each sample, from checks/shm_scan.py's per-read values (DUMP).
# For each read: the fraction of the redraws (its sample, the same x) whose statistic is at least the read's (with +1 for the read itself). If the expected
# rates explain the reads, that fraction is spread evenly between 0 and 1, so the fraction of reads below t is t (dashed line).
# Greenwood's statistic (the rate going up and down along V); one panel per x range.
# shm_scan_fig.py <outfname>
import sys, json, collections, numpy, glob, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
D = '/tmp/dralph/alrm/af/checks/scan'
SAMPLES = [('simulation (80 runs)', ['sim-clonal', 'sim-e2e', 'sim-base10'], '#52514e', 2.2),
           ('Briney 326780, replicates 1-6', ['briney-326780-%d' % i for i in range(1, 7)], '#2a78d6', 1.0),
           ('Gidoni, 10 subjects', ['gidoni'], '#eb6834', 2.2),
           ('Tang, naive files', ['tang-naive'], '#1baf7a', 2.2),
           ('Tang, other B-cell files', ['tang-pass'], '#eda100', 2.2)]
XR = [(2, 10), (11, 23), (24, 80)]
STATS = [('greenwood', 'Greenwood\'s statistic (rate going up and down along V)')]
T = numpy.logspace(-3, 0, 60)
def tailfracs(lab, st):
    d = json.load(open('%s/dump-%s-%s.json' % (D, st, lab)))
    nul = collections.defaultdict(list)
    for x, s in d['null']: nul[x].append(s)
    nul = {x : numpy.sort(v) for x, v in nul.items()}
    out = collections.defaultdict(list)
    for x, s in d['obs']:
        v = nul[x]; nge = len(v) - numpy.searchsorted(v, s, side='left')
        for i, (lo, hi) in enumerate(XR):
            if lo <= x <= hi: out[i].append((nge + 1) / (len(v) + 1))
    return out
fig, axes = plt.subplots(len(STATS), len(XR), figsize=(15, 5.6), sharex=True, sharey=True, squeeze=False)
for r, (st, stitle) in enumerate(STATS):
    for name, labs, col, lw in SAMPLES:
        per = [tailfracs(lab, st) for lab in labs if os.path.exists('%s/dump-%s-%s.json' % (D, st, lab))]
        if name.startswith('Briney'):
            groups = [(p, lw) for p in per]  # each replicate its own thin line
        else:
            pooled = collections.defaultdict(list)
            for p in per:
                for i, v in p.items(): pooled[i] += v
            groups = [(pooled, lw)]
        for gi, (p, w) in enumerate(groups):
            for c in range(len(XR)):
                v = numpy.array(p.get(c, []))
                if len(v) < 50: continue
                y = [numpy.mean(v <= t) for t in T]
                axes[r, c].plot(T, y, color=col, lw=w, label=name if gi == 0 else None)
    for c, (lo, hi) in enumerate(XR):
        ax = axes[r, c]
        ax.plot(T, T, color='#a3a29b', ls='--', lw=1.2, label='if the expected rates explain the reads' if c == 0 else None)
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1e-3, 1); ax.set_ylim(1e-3, 1)
        ax.set_title('%s\nx = %d-%d' % (stitle, lo, hi) if c == 0 else 'x = %d-%d' % (lo, hi), fontsize=10, loc='left')
        ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False); ax.grid(alpha=0.25, lw=0.5)
        if r == len(STATS) - 1: ax.set_xlabel('t')
        if c == 0: ax.set_ylabel('fraction of reads for which a fraction t or less\nof the redraws is as uneven as the read')
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc='lower center', ncol=3, frameon=False, fontsize=10, bbox_to_anchor=(0.5, -0.01))
fig.suptitle('How uneven each read\'s V mutations are, against redraws of the same read\'s mutations from the sample\'s rates at each position', fontsize=11, x=0.01, ha='left')
plt.tight_layout(rect=(0, 0.1, 1, 0.95))
plt.savefig(sys.argv[1], dpi=130)
