# add --drop-top-bins: in every fit, leave out the reads at an x where no carrier of all the tested bases can be (no read in the fit has
# x + (number of tested bases) mutations): the top bins, which otherwise hold only non-carriers. Edits copies, compiles, then os.replace.
import os, py_compile, shutil
edits = {
 'levelfree-frozen8.py' : [
  ("        n = Np[:-1] - C[:-1] + C[1:]  # reads with x other mutations: non-carriers with total x, plus carriers with total x + 1 (reads not observed at p left out)\n        nk[pb] = (n, k)",
   "        n = Np[:-1] - C[:-1] + C[1:]  # reads with x other mutations: non-carriers with total x, plus carriers with total x + 1 (reads not observed at p left out)\n        if args.drop_top_bins:  # no read has x + 1 mutations, so no carrier can be at x: the bin holds only non-carriers\n            n, k = numpy.where(N_all[1:] == 0, 0., n), numpy.where(N_all[1:] == 0, 0., k)\n        nk[pb] = (n, k)"),
  ("    xs, ys = [], []\n    for n, m in reads:\n        nS = len(Sset & m)\n        xs.append(min(n - nS, xmax))\n        ys.append(1. if nS == len(Sset) else 0.)",
   "    xs, ys = [], []\n    totals = set(n for n, _ in reads)\n    for n, m in reads:\n        nS = len(Sset & m)\n        if args.drop_top_bins and n - nS + len(Sset) not in totals:  # no read could carry all of S at this x\n            continue\n        xs.append(min(n - nS, xmax))\n        ys.append(1. if nS == len(Sset) else 0.)"),
  ("    reads = [(n, m) for n, m in reads if not (unobs(m) & allpos)]\n    xs = numpy.array([min(n - len(allS & m), xmax) for n, m in reads])",
   "    reads = [(n, m) for n, m in reads if not (unobs(m) & allpos)]\n    if args.drop_top_bins:  # leave out reads at an x where no read could have all of the new alleles' bases\n        totals = set(n for n, _ in reads)\n        reads = [(n, m) for n, m in reads if n - len(allS & m) + N in totals]\n    xs = numpy.array([min(n - len(allS & m), xmax) for n, m in reads])"),
  ("parser.add_argument('--weight-carriers', action='store_true',",
   "parser.add_argument('--drop-top-bins', action='store_true', help='in every fit, leave out reads at an x where no read could carry all of the tested bases (no read in the fit has x + (number of tested bases) mutations): those bins hold only non-carriers, which biases every fit at the highest x')\nparser.add_argument('--weight-carriers', action='store_true',"),
 ],
 'link.py' : [
  ("    xs, ys = [], []\n    for n, m in reads:\n        if unobs(m) & Spos:  # not observed at one of S's positions\n            continue\n        nS = len(Sset & m)\n        xs.append(min(n - nS, xmax)); ys.append(1. if nS == len(Sset) else 0.)",
   "    xs, ys = [], []\n    totals = set(n for n, _ in reads)\n    for n, m in reads:\n        if unobs(m) & Spos:  # not observed at one of S's positions\n            continue\n        nS = len(Sset & m)\n        if args.drop_top_bins and n - nS + len(Sset) not in totals:  # no read could carry all of S at this x\n            continue\n        xs.append(min(n - nS, xmax)); ys.append(1. if nS == len(Sset) else 0.)"),
 ],
 'i1v2.py' : [
  ("        Sset = set(S); xs, ys = [], []\n        for n, m in pooled:\n            if unobs(m) & set(D):  # not observed at one of the positions where X and N differ\n                continue\n            nS = len(Sset & m); xs.append(min(n - nS, xmax)); ys.append(1. if nS == len(Sset) else 0.)",
   "        Sset = set(S); xs, ys = [], []\n        totals = set(n for n, _ in pooled)\n        for n, m in pooled:\n            if unobs(m) & set(D):  # not observed at one of the positions where X and N differ\n                continue\n            nS = len(Sset & m)\n            if args.drop_top_bins and n - nS + len(Sset) not in totals:  # no read could carry all of X's bases at this x\n                continue\n            xs.append(min(n - nS, xmax)); ys.append(1. if nS == len(Sset) else 0.)"),
 ],
}
for b, reps in edits.items():
    f = '/tmp/dralph/alrm/af/' + b
    s = open(f).read()
    for a, c in reps:
        assert s.count(a) == 1, (b, a[:70])
        s = s.replace(a, c)
    open(f + '.new', 'w').write(s)
    py_compile.compile(f + '.new', doraise=True)
    shutil.copy2(f, f.replace('.py', '-before-droptop.py'))
    os.replace(f + '.new', f)
    print(b, 'ok')
