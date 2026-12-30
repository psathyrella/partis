# add --allele-shm: in the group test, the link and the neighbour test, the allele's share at x is rho * q(x), q(x) = (1 - 3 h(x))^|S| the chance that
# SHM left all of its |S| bases unchanged (a position mutates with probability about 3 h(x)); without it the model assumes an allele's reads keep all
# their bases, which underestimates rho at high mutation. Edits copies, compiles, then os.replace.
import os, py_compile, shutil
edits = {
 'levelfree-frozen8.py' : [
  ("    def nll_model(rho, lam):\n        return nll(rho + (1 - rho) * shm_part(lam), n, k)",
   "    q = keep_prob(hx, len(S))\n    def nll_model(rho, lam):\n        return nll(rho * q + (1 - rho) * shm_part(lam), n, k)"),
  ("    curves = {'n' : n, 'k' : k, 'p0' : p_null if args.stage3_null_w0 else shm_part(1.), 'p1' : rho + (1 - rho) * shm_part(1.)} if args.plotdir is not None else {}\n    n_with_none",
   "    curves = {'n' : n, 'k' : k, 'p0' : p_null if args.stage3_null_w0 else shm_part(1.), 'p1' : rho * q + (1 - rho) * shm_part(1.)} if args.plotdir is not None else {}\n    n_with_none"),
  ("def stage3(S, reads, xmax, s1, hx):  # joint fit for group S",
   "def keep_prob(hx, n_bases):  # --allele-shm: chance that SHM changed none of an allele's n_bases bases at each x (a position mutates with probability about 3 h(x)); otherwise 1\n    if not args.allele_shm:\n        return numpy.ones(len(hx))\n    return numpy.clip(1 - 3 * numpy.asarray(hx), 0., 1.) ** n_bases\n\ndef stage3(S, reads, xmax, s1, hx):  # joint fit for group S"),
  ("parser.add_argument('--drop-top-bins', action='store_true',",
   "parser.add_argument('--allele-shm', action='store_true', help='group test, link and neighbour test: the allele\\'s share at x is rho * (1 - 3 h(x))^|S|, allowing for SHM changing its own bases (otherwise its reads are assumed to keep all of them, which underestimates rho at high mutation)')\nparser.add_argument('--drop-top-bins', action='store_true',"),
 ],
 'link.py' : [
  ("    r = minimize_scalar(lambda rho: nll(rho + (1 - rho) * p1, n, k), bounds=(0., 1.), method='bounded')\n    return {'rho' : r.x, 'lr' : 2 * (l0 - min(r.fun, l0)), 'n_all' : int(k.sum()), 'n' : n, 'k' : k, 'p0' : p0, 'p1' : r.x + (1 - r.x) * p1}",
   "    q = keep_prob(hx, len(S))\n    r = minimize_scalar(lambda rho: nll(rho * q + (1 - rho) * p1, n, k), bounds=(0., 1.), method='bounded')\n    return {'rho' : r.x, 'lr' : 2 * (l0 - min(r.fun, l0)), 'n_all' : int(k.sum()), 'n' : n, 'k' : k, 'p0' : p0, 'p1' : r.x * q + (1 - r.x) * p1}"),
 ],
 'i1v2.py' : [
  ("        l0 = nll(p0, nb, kb)\n        r = minimize_scalar(lambda rho: nll(rho + (1 - rho) * p1, nb, kb), bounds=(0., 1.), method='bounded')",
   "        l0 = nll(p0, nb, kb)\n        q = keep_prob(hx, len(S))\n        r = minimize_scalar(lambda rho: nll(rho * q + (1 - rho) * p1, nb, kb), bounds=(0., 1.), method='bounded')"),
 ],
}
for b, reps in edits.items():
    f = '/tmp/dralph/alrm/af/' + b
    s = open(f).read()
    for a, c in reps:
        assert s.count(a) == 1, (b, a[:80])
        s = s.replace(a, c)
    open(f + '.new', 'w').write(s)
    py_compile.compile(f + '.new', doraise=True)
    shutil.copy2(f, f.replace('.py', '-before-alleleshm.py'))
    os.replace(f + '.new', f)
    print(b, 'ok')
