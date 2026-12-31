# P17: the mutation rate close to the ends of each read's V span, relative to the same positions well inside other reads (checks/boundary_rate.py), by
# distance from the read's 5' start and from V's 3' end in the read; one line per sample, coloured by data set. Log and linear rows.
# boundary_fig.py <boundary_rate.py output> <out png>
import sys, json, numpy
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
res = json.loads(open(sys.argv[1]).read().strip().split('\n')[-1])
COL = {'briney' : '#2a78d6', 'gidoni' : '#1baa7d', 'tang-naive' : '#e3a21a', 'tang-pass' : '#c2410c', 'simulation' : '#6b6b6b'}
def kind(lab):
    if lab.startswith('sim'): return 'simulation'
    if lab.startswith('tang'): return 'tang-naive' if lab.endswith('naive') else 'tang-pass'
    return lab.split('-')[0]
fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
seen = set()
for lab, r in res.items():
    k = kind(lab)
    for c, side in enumerate('53'):
        n = numpy.array(r[side]['n']); y = numpy.array(r[side]['ratio'], float); y[n < 30] = numpy.nan  # fewer than 30 reads at that distance: not drawn
        for row in range(2):
            axes[row, c].plot(numpy.arange(len(y)), y, color=COL[k], lw=1.2, alpha=0.7, label=None if (k in seen or row or c) else k.replace('tang-pass', 'tang other'))
    seen.add(k)
for c, side in enumerate(["5' start", "3' end"]):
    for row in range(2):
        ax = axes[row, c]; ax.axhline(1, color='#999', lw=0.8, ls='--')
        if row == 0: ax.set_yscale('log'); ax.set_title('distance from the read\'s %s' % side, loc='left', fontsize=10)
        else: ax.set_ylim(0, 12); ax.set_xlabel('distance (bases) from the read\'s %s of V' % side)
        ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
axes[0, 0].set_ylabel('mutation rate / rate well inside reads (log)'); axes[1, 0].set_ylabel('mutation rate / rate well inside reads (linear)')
axes[0, 0].legend(frameon=False, fontsize=9)
fig.suptitle('Mutation rate close to the ends of the read\'s V, relative to the same positions at least 20 bases inside other reads (distances with fewer than 30 reads not drawn)', fontsize=10, x=0.01, ha='left')
plt.tight_layout(); plt.savefig(sys.argv[2], dpi=110)
