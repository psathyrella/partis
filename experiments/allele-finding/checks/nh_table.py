# V naive accuracy table (q/naive_hamming.py outputs, <replay dir>/nh/<method>.json) over the 192 whole repertoires: per group (simulation kind and sample
# size), the summed V naive Hamming distance over all reads and replays, and its mean per read, for each method. nh_table.py [method ...]
import sys, os, json, collections
dirs = open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt').read().split()
meths = sys.argv[1:] or ["true", 'main', 'removal', 'f8i1-kcpdhkgilevr-t0.1', 'f8i1-m4evr-t0.1', 'f8i1-m4evcr-t0.1']
lab = {"true" : "true set", 'main' : 'main', 'removal' : 'removal (#500)', 'f8i1-kcpdhkgilevr-t0.1' : 'current settings', 'f8i1-m4evr-t0.1' : 'm4evr', 'f8i1-m4evcr-t0.1' : 'm4evcr'}
tot = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0, 0]))  # group -> method -> [sum, n reads, n replays]
for d in dirs:
    grp = d.split('/')[6]
    res = {m : json.load(open('%s/nh/%s.json' % (d, m))) for m in meths if os.path.exists('%s/nh/%s.json' % (d, m))}
    if len(res) < len(meths): continue  # only replays with every method, so each column sums over the same reads
    for m, r in res.items():
        t = tot[grp][m]; t[0] += r['sum']; t[1] += r['n_reads']; t[2] += 1
print('V naive Hamming distance (true vs inferred naive sequence over the true V region, smith-waterman annotation with each final set): total over all reads of the group\'s replays (mean per read)')
print('| group | replays | ' + ' | '.join(lab.get(m, m) for m in meths) + ' |')
print('|---|---|' + '---|' * len(meths))
allt = collections.defaultdict(lambda: [0, 0, 0])
for g in sorted(tot):
    n = tot[g][meths[0]][2]
    print('| %s | %d | ' % (g, n) + ' | '.join('%d (%.4f)' % (tot[g][m][0], tot[g][m][0] / max(tot[g][m][1], 1)) for m in meths) + ' |')
    for m in meths:
        for i in range(3): allt[m][i] += tot[g][m][i]
print('| all | %d | ' % allt[meths[0]][2] + ' | '.join('%d (%.4f)' % (allt[m][0], allt[m][0] / max(allt[m][1], 1)) for m in meths) + ' |')
