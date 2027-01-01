#!/usr/bin/env python
# Prototype allele caller on a recorded allele finding run (afrec.json from replay.sh), for comparison with main's calls. Not partis code.
#
# For template A, each read r has n_r V mutations (in A's non-excluded region) and a set of (position, base) mutations.
# Single-position test, per (position p, base b): x_r = n_r minus 1 if r carries b at p, else n_r (the read's number of *other* mutations).
#   Null (SHM only): P(r carries b at p) = 1 - exp(-w_pb * h(x_r)), with h(x) shared by all positions of the gene (rank 1).
#   Alt: rho + (1 - rho) * null, i.e. a share rho of reads carries b at p whatever their mutation level.
#   h(x) is the summed mutation fraction over all (p, b) at each x, which is close to the null for nearly every position.
# Grouping: flagged (p, b) are grouped by co-occurrence in the same reads.
# Group test, per group S: y_r = r carries all of S; x_r = n_r - |S carried|; null = product over S, alt = rho + (1 - rho) * null.
# A new allele is called for S if rho_S >= --min-rho and the likelihood ratio passes --min-lr. The template is kept if the
# reads carrying none of S's bases are more than --min-rho of the template's reads after subtracting B's expected reverted reads.
# Rounds: reads carrying S are moved to the new allele (S removed from their mutations), and the single-position test, grouping and group test repeat on each allele's reads.
from __future__ import print_function
import sys, json, argparse, collections, math, os
import numpy
import scipy.sparse
from scipy.optimize import minimize_scalar, minimize

parser = argparse.ArgumentParser()
parser.add_argument('--afrec', required=True)
parser.add_argument('--gl-seqs', required=True, help='json: gene -> seq for the inference starting set')
parser.add_argument('--min-rho', type=float, default=0.02)
parser.add_argument('--min-lr', type=float, default=30.)
parser.add_argument('--min-lr-candidate', type=float, default=10., help='single-position test threshold for positions that go on to grouping; a group of 2 or more is then tested jointly at --min-lr, a single position needs --min-lr in the single-position test too')
parser.add_argument('--min-count', type=int, default=5, help='skip (p, b) carried by fewer reads than this')
parser.add_argument('--min-carriers', type=int, default=0, help='an inferred allele needs at least this many reads in the group test with all of its bases (with --keep-clone-reads, at most one per collapse group, since later reads of a group are unobserved at positions mutated in an earlier one). Main\'s allele finding needs 30 mutated reads at a position (n_muted_min), counting one read per clone')
parser.add_argument('--max-snps', type=int, default=8)
parser.add_argument('--n-rounds', type=int, default=2)
parser.add_argument('--keep-snp-changes', action='store_true', help='keep an allele found in round 2 that changes one of the SNPs of the new allele it was found on (its sequence already has the change), instead of discarding it')
parser.add_argument('--max-n-mutes', type=int, help='if set, ignore reads with more mutations than this (main uses 23)')
parser.add_argument('--only-chosen', action='store_true', help='use only clone-collapse representatives (main\'s read set)')
parser.add_argument('--keep-clone-reads', action='store_true', help='(I10 a) instead of --only-chosen: use every read in the collapse\'s groups (afrec \'groups\'); within each group, in order of fewest mutations, a read is not observed at any position mutated in an earlier read of the group (left out of the counts there, for every base), and keeps its full mutation count')
parser.add_argument('--debug', type=int, default=0)
parser.add_argument('--subsample', type=int, help='use a random subsample of this many reads (all genes together)')
parser.add_argument('--seed', type=int, default=1)
parser.add_argument('--h-by-base', action='store_true', help='one shared shape h(x) per germline base (A, C, G, T) instead of one for the whole gene, since A/T and C/G mutations come from different pathways')
parser.add_argument('--rho-floor-quantile', type=float, help='if set, raise --min-rho to this quantile of the stage-1 rho of every (gene, position, base) in the sample (most of which are not alleles), so the floor follows the sample\'s own background (sequencing error, early hot spots, misassigned reads)')
parser.add_argument('--x0-check', action='store_true', help='reject a group whose share among reads with no other mutations (x = 0) is well below its fitted rho: a new allele\'s share is the same at every x, while a hot spot that mutates early is near 0 at x = 0. Applied only when the x = 0 bin is expected to hold >= 10 of the group\'s reads')
parser.add_argument('--consensus-extend', action='store_true', help='after a group passes, add every visible position where >= 60%% of the reads carrying the whole group have the same non-template base (the rest of an allele whose other differences weren\'t flagged, e.g. a different gene\'s reads)')
parser.add_argument('--saturating-null', action='store_true', help='null rate c * (1 - exp(-w h(x) / c)) with a per-(p, b) ceiling c, since a position\'s fraction carrying one base levels off below 1')
parser.add_argument('--smooth-h', action='store_true', help='replace the shared shape h(x) with its weighted isotonic (non-decreasing) fit, weights = reads at each x: h(x) is noisy where few reads have that many mutations')
parser.add_argument('--stage3-refit', action='store_true', help='group test: refit one multiplier on the group\'s SHM rates separately under the null and the alternative, instead of using the rates fitted in the single-position test with rho free')
parser.add_argument('--outfname')
parser.add_argument('--drop-top-bins', action='store_true', help='in every fit, leave out reads at an x where no read could carry all of the tested bases (no read in the fit has x + (number of tested bases) mutations): those bins hold only non-carriers, which biases every fit at the highest x')
parser.add_argument('--weight-carriers', action='store_true', help='grouping and --consensus-extend count each carrier with its probability of carrying the base(s) from the allele rather than SHM (from the single-position test / group test fit at the read\'s x), instead of counting every carrier as 1, so that reads with many mutations, which carry hot-spot bases by SHM, don\'t swamp the allele\'s own reads')
parser.add_argument('--groups-all', action='store_true', help='with --keep-clone-reads: use the recording\'s collapse groups of every read (\'groups_all\', in afrec-g.json), including reads with more than 23 mutations, so that --max-n-mutes above 23 has reads to add')
parser.add_argument('--cross-closest', action='store_true', help='(with --pooled-h) after the first pass, move each read to another template if that template or one of its first-pass new alleles is strictly closer to the read than its own template (same length, within --max-snps)')
parser.add_argument('--stage3-null-w0', action='store_true', help='group test: the SHM-only explanation (rho = 0) uses each position\'s rate fitted with rho = 0 in the single-position test (w0), as the link does, rather than the rate fitted with rho free (w1)')
parser.add_argument('--pooled-h', action='store_true', help='measure the shared SHM shape h(x) once from every gene\'s reads (each gene\'s h(x) weighted by its reads at each x), instead of from each template\'s own reads; each (position, base) keeps its own w')
parser.add_argument('--max-w', type=float, help='upper limit on w, each (position, base)\'s SHM rate relative to h(x), in every fit (single-position test, group test, template test, and the link and the neighbour test, which use these fits); without it w is searched up to e^6 = 403 in the single-position test and e^10 in the template test')
parser.add_argument('--spans', choices=['mask', 'quantile', 'cap'], help='(P17; needs --keep-clone-reads and an afrec.json with \'spans\') which positions of each read count, from every read\'s V span: mask: each read is observed only inside its own span less --span-margin at each end, and no read is dropped; quantile: main\'s way, each gene leaves out the 5\' and 3\' deletion lengths that cover --span-quantile of its reads, drops reads with longer deletions, and is left out if fewer than 150 positions remain; cap: as quantile at 0.99, with each exclusion at most --span-cap')
parser.add_argument('--span-margin', type=int, default=0, help='--spans mask: positions left out inside the 5\' end of each read\'s span (and inside the 3\' end, unless --span-margin-3p is set)')
parser.add_argument('--span-margin-3p', type=int, help='--spans mask: positions left out inside the 3\' end of each read\'s span (default: --span-margin)')
parser.add_argument('--drop-past-cyst', help='--spans: comma-separated germline dirs (later ones override earlier) whose conserved cysteine positions are used to drop every read whose V span ends before the end of its gene\'s cysteine codon (span end < cyst + 3): a V 3\' deletion never removes the cysteine, so such a read\'s V 3\' end is wrong')
parser.add_argument('--span-quantile', type=float, default=0.99, help='--spans quantile')
parser.add_argument('--span-cap', type=int, default=15, help='--spans cap')
parser.add_argument('--plotdir', help='if set, write plots of every step (h(x), single-position test, group test, template test, clone collapse) and an index.html here')
args = parser.parse_args()

rec = json.load(open(args.afrec))
glseqs = json.load(open(args.gl_seqs))
cyst_pos = None
if args.drop_past_cyst is not None:
    sys.path.insert(0, '/tmp/dralph/wt-af')
    from partis import glutils as _glutils
    cyst_pos = {}
    for _d in args.drop_past_cyst.split(','):
        cyst_pos.update(_glutils.read_glfo(_d, 'igh')['cyst-positions'])
chosen = set(rec['chosen'])
PLOT_STASH = {}  # the single-position test's per-gene values, kept for plotting (--plotdir)
if args.plotdir is not None:
    sys.path.insert(0, '/tmp/dralph/alrm/af')
    import protoplots

class Read(frozenset):  # a read's observed mutations (position, base), with .u, the positions where it isn't observed (--keep-clone-reads)
    def __new__(cls, muts, u=frozenset()):
        r = frozenset.__new__(cls, muts); r.u = frozenset(u); return r
def unobs(m):
    return getattr(m, 'u', frozenset())
def span_records():  # (P17, --spans) uid -> (gene, n, observed mutations, unobserved positions) from rec['spans'], or None for a read that is dropped
    sp = rec['spans']
    if cyst_pos is not None:  # --drop-past-cyst: drop reads whose V ends before the end of the conserved cysteine codon
        missing = set(g for g, _, _, _, _ in sp.values() if g not in cyst_pos)
        assert not missing, 'no cysteine position for %s' % ' '.join(sorted(missing))
        sp = {u : v for u, v in sp.items() if v[2] >= cyst_pos[v[0]] + 3}
    excl = {}
    if args.spans in ('quantile', 'cap'):
        dels = collections.defaultdict(lambda: ([], []))
        for u, (g, st, en, _, _) in sp.items():
            dels[g][0].append(st); dels[g][1].append(len(glseqs[g]) - en)
        q = args.span_quantile if args.spans == 'quantile' else 0.99
        def qlen(v):  # as allelefinder.set_excluded_bases(): the smallest deletion length whose cumulative share of reads is above q
            c = collections.Counter(v); run = 0
            for d in sorted(c):
                run += c[d]
                if run / len(v) > q: return d
            return max(v)
        for g, (d5, d3) in dels.items():
            e5, e3 = qlen(d5), qlen(d3)
            if args.spans == 'cap': e5, e3 = min(e5, args.span_cap), min(e3, args.span_cap)
            excl[g] = (e5, e3) if len(glseqs[g]) - e5 - e3 >= 150 else None  # main's --min-allele-finding-gene-length
    out = {}
    for u, (g, st, en, muts, amb) in sp.items():
        L = len(glseqs[g])
        if args.spans == 'mask':
            lo, hi = st + args.span_margin, en - (args.span_margin if args.span_margin_3p is None else args.span_margin_3p)
        else:
            if excl[g] is None or st > excl[g][0] or L - en > excl[g][1]:
                out[u] = None; continue
            lo, hi = excl[g][0], L - excl[g][1]
        obs = [(p, b) for p, b in muts if lo <= p < hi]
        out[u] = (g, len(obs), obs, frozenset(range(0, max(lo, 0))) | frozenset(range(max(hi, 0), L)) | frozenset(p for p in amb if lo <= p < hi))
    return out

def load_reads(uids=None):  # gene -> [(n, Read)], n the read's full mutation count
    out = collections.defaultdict(list)
    if args.spans is not None:  # P17: every read's span (rec['spans']) and the collapse groups of all of them (rec['groups_span']); --keep-clone-reads as below
        assert args.keep_clone_reads
        srec = span_records()
        uset = None if uids is None else set(uids)
        for grp in rec['groups_span']:
            grp = [u for u in grp if srec.get(u) is not None and (uset is None or u in uset) and (args.max_n_mutes is None or srec[u][1] <= args.max_n_mutes)]
            seen = set()
            for uid in sorted(grp, key=lambda q: (srec[q][1], q)):
                gene, n, muts, un = srec[uid]
                u = frozenset(seen)
                out[gene].append((n, Read([(p, b) for p, b in muts if p not in u], u | un)))
                seen |= set(p for p, _ in muts)
        return out
    if args.keep_clone_reads:
        uset = None if uids is None else set(uids)  # a subsample (--subsample) keeps only its own reads of each group
        for grp in rec['groups_all' if args.groups_all else 'groups']:
            grp = [u for u in grp if u in rec['reads'] and (uset is None or u in uset) and (args.max_n_mutes is None or rec['reads'][u][1] <= args.max_n_mutes)]
            seen = set()  # positions mutated in an earlier read of the group
            for uid in sorted(grp, key=lambda q: (rec['reads'][q][1], q)):
                gene, n, muts = rec['reads'][uid]
                u = frozenset(seen)
                out[gene].append((n, Read([(p, b) for p, b in muts if p not in u], u)))
                seen |= set(p for p, _ in muts)
        return out
    for uid in (sorted(rec['reads']) if uids is None else uids):
        gene, n, muts = rec['reads'][uid]
        if args.only_chosen and uid not in chosen:
            continue
        if args.max_n_mutes is not None and n > args.max_n_mutes:
            continue
        out[gene].append((n, Read((p, b) for p, b in muts)))
    return out

def isotonic(y, w):  # weighted pool-adjacent-violators: the non-decreasing fit to y
    blocks = []  # [value, weight, length]
    for yi, wi in zip(y, w):
        blocks.append([yi, max(wi, 1e-9), 1])
        while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
            v2, w2, l2 = blocks.pop(); v1, w1, l1 = blocks.pop()
            blocks.append([(v1 * w1 + v2 * w2) / (w1 + w2), w1 + w2, l1 + l2])
    return numpy.array([v for v, _, l in blocks for _ in range(l)])

def bin_counts(xs, ys, xmax):
    xs = numpy.asarray(xs, dtype=int)  # an empty list would otherwise be float
    n = numpy.bincount(xs, minlength=xmax + 1).astype(float)
    k = numpy.bincount(xs, weights=ys, minlength=xmax + 1).astype(float)
    return n, k

def nll(pi, n, k):
    pi = numpy.clip(pi, 1e-12, 1 - 1e-12)
    return -numpy.sum(k * numpy.log(pi) + (n - k) * numpy.log(1 - pi))

def fit_null_alt(n, k, hx, jstart=0, r0=None):  # n, k per x bin; hx shared shape; the offset applies at x >= <jstart>. returns (w, nll0, rho, w_alt, nll1, r0)
    def pnull(w): return 1 - numpy.exp(-w * hx)
    if r0 is None:
        r0 = minimize_scalar(lambda lw: nll(pnull(math.exp(lw)), n, k), bounds=(-20, LW_MAX), method='bounded')
    w0, l0 = math.exp(r0.x), r0.fun
    step = (numpy.arange(len(hx)) >= jstart).astype(float)
    def f1(par):
        rho, lw = par
        rx = rho * step
        return nll(rx + (1 - rx) * pnull(math.exp(lw)), n, k)
    best = None
    for rho_start in [0.01, 0.1, 0.5, 0.9]:
        r1 = minimize(f1, [rho_start, r0.x], bounds=[(0., 1.), (-20, LW_MAX)], method='L-BFGS-B')
        if best is None or r1.fun < best.fun:
            best = r1
    rho, lw1 = best.x
    l1 = min(best.fun, l0)
    if True:
        return w0, l0, rho, math.exp(lw1), l1, r0
    return w0, l0, rho, math.exp(lw1), l1

RHO_GRID = numpy.concatenate([[0.], numpy.logspace(-3.5, 0, 50)])
LW_GRID = numpy.linspace(-12., 6., 91)  # log w
if args.max_w is not None:
    LW_GRID = numpy.append(LW_GRID[LW_GRID < math.log(args.max_w)], math.log(args.max_w))
LW_MAX = 10. if args.max_w is None else math.log(args.max_w)  # upper bound on log w in the continuous fits

C_GRID = numpy.array([1., 0.7, 0.5, 0.35, 0.25, 0.18, 0.12, 0.08])
def grid_fit(N, K, hx, jstarts):  # N, K: (n_pb, X) reads and carriers per x. For each pb: null (rho = 0) and best alt over rho, w, jstart on a grid. Returns dict of arrays
    X = len(hx)
    W = numpy.exp(LW_GRID)
    if args.saturating_null:  # the w axis runs over (c, w) pairs
        p0 = numpy.concatenate([c * (1 - numpy.exp(-numpy.outer(W, hx) / c)) for c in C_GRID])
        Cs = numpy.repeat(C_GRID, len(W))
        W = numpy.tile(W, len(C_GRID))
    else:
        p0 = 1 - numpy.exp(-numpy.outer(W, hx))  # (n_w, X)
        Cs = numpy.ones(len(W))
    best = None
    for j in jstarts:
        step = (numpy.arange(X) >= j).astype(float)
        rx = numpy.outer(RHO_GRID, step)  # (n_rho, X)
        P = rx[:, None, :] + (1 - rx[:, None, :]) * p0[None, :, :]  # (n_rho, n_w, X)
        P = numpy.clip(P, 1e-12, 1 - 1e-12)
        lP, l1P = numpy.log(P).reshape(-1, X), numpy.log(1 - P).reshape(-1, X)
        ll = lP @ K.T + l1P @ (N - K).T  # (n_rho * n_w, n_pb)
        ll = ll.reshape(len(RHO_GRID), len(W), -1)
        if best is None:
            null_ll = ll[0].max(axis=0)
            null_iw = ll[0].argmax(axis=0)
            best = {'ll' : numpy.full(N.shape[0], -numpy.inf), 'rho' : numpy.zeros(N.shape[0]), 'w1' : numpy.zeros(N.shape[0]), 'jstart' : numpy.zeros(N.shape[0], dtype=int)}
        flat = ll.reshape(-1, ll.shape[2])
        imax = flat.argmax(axis=0)
        llmax = flat.max(axis=0)
        better = llmax > best['ll']
        irho, iw = numpy.unravel_index(imax, (len(RHO_GRID), len(W)))
        best['ll'] = numpy.where(better, llmax, best['ll'])
        best['rho'] = numpy.where(better, RHO_GRID[irho], best['rho'])
        best['w1'] = numpy.where(better, W[iw], best['w1'])
        best['c1'] = numpy.where(better, Cs[iw], best.get('c1', numpy.ones(N.shape[0])))
        best['jstart'] = numpy.where(better, j, best['jstart'])
    best['lr'] = 2 * (best['ll'] - null_ll)
    best['w0'] = W[null_iw]
    best['c0'] = Cs[null_iw]
    return best

POOLED_H = {}  # --pooled-h: 'h' and 'n' (reads at each x, summed over genes)
def set_pooled_h(reads_by_gene):
    xmax = max(n for rl in reads_by_gene.values() for n, _ in rl)
    hsum, nsum = numpy.zeros(xmax + 1), numpy.zeros(xmax + 1)
    for key, rl in reads_by_gene.items():
        if len(rl) == 0:
            continue
        _, N_all, hx = raw_h(rl, xmax, L=len(glseqs[key.split('|')[0]]))
        hw = h_weights(N_all)
        hsum += hw * hx; nsum += hw
    POOLED_H.update({'h' : hsum / numpy.maximum(nsum, 1), 'n' : nsum})

def pooled_for(xmax):  # pooled h(x) and its read counts on 0..xmax, extended with the last value past the pooled maximum
    h, n = POOLED_H['h'], POOLED_H['n']
    if xmax + 1 > len(h):
        h = numpy.concatenate([h, numpy.full(xmax + 1 - len(h), h[-1])]); n = numpy.concatenate([n, numpy.zeros(xmax + 1 - len(n))])
    return h[: xmax + 1], n[: xmax + 1]

def stage1(reads, xmax, tseq=None):  # reads: list of (n, frozenset of (p, b)); returns {(p, b) : info}, and the shared shape h(x)
    nk, N_all, hx = raw_h(reads, xmax, L=None if tseq is None else len(tseq))
    hx_raw, hweights = hx.copy(), h_weights(N_all)
    if args.pooled_h and len(POOLED_H) > 0:  # empty during --pooled-h's first pass, which uses each template's own h(x)
        hx, hweights = pooled_for(xmax)
        hx_raw = hx.copy()
    if args.smooth_h:
        hx = isotonic(hx, hweights)
    if args.plotdir is not None:
        PLOT_STASH.update({'hx_raw' : hx_raw, 'N_all' : N_all[:-1], 'nk' : nk})
    return stage1_rest(nk, hx, tseq)

def h_weights(N_all):  # reads at each x that count toward h(x) (in pooling and smoothing): with --drop-top-bins none at an x where no read has x + 1 mutations, since raw_h() sets h(x) = 0 there
    w = N_all[:-1].copy()
    if args.drop_top_bins:
        w[N_all[1:] == 0] = 0.
    return w

def raw_h(reads, xmax, L=None):  # L: the template's length, so that h(x) is the mean over all its (position, base) pairs. per-(position, base) read and carrier counts at each x, reads at each total count, and the measured shared shape h(x)
    ns = numpy.array([n for n, _ in reads])
    N_all = numpy.bincount(ns, minlength=xmax + 2).astype(float)
    carrier_n = collections.defaultdict(list)
    unobs_n = collections.defaultdict(list)  # position -> mutation counts of the reads not observed there
    for n, m in reads:
        for pb in m:
            carrier_n[pb].append(n)
        for p in unobs(m):
            unobs_n[p].append(n)
    U = {p : numpy.bincount(ns, minlength=xmax + 2).astype(float) for p, ns in unobs_n.items()}
    nk = {}
    for pb, cns in carrier_n.items():
        C = numpy.bincount(cns, minlength=xmax + 2).astype(float)
        k = C[1:]  # carriers with total n have n - 1 other mutations
        Np = N_all - U[pb[0]] if pb[0] in U else N_all
        n = Np[:-1] - C[:-1] + C[1:]  # reads with x other mutations: non-carriers with total x, plus carriers with total x + 1 (reads not observed at p left out)
        if args.drop_top_bins:  # no read has x + 1 mutations, so no carrier can be at x: the bin holds only non-carriers
            n, k = numpy.where(N_all[1:] == 0, 0., n), numpy.where(N_all[1:] == 0, 0., k)
        nk[pb] = (n, k)
    # shared shape: at each x, the mean over every possible (p, b) of the fraction carrying it, leaving out the top 1% at that x (new alleles' positions)
    if L is None:  # without the template's length, count only positions with a mutation (which inflates h(x) where few positions have one)
        L = len(set(p for p, _ in carrier_n)) or 1
    fracs = numpy.array([k / numpy.maximum(n, 1) for n, k in nk.values()])  # (n_pb, xmax + 1)
    n_trim = max(1, int(0.01 * len(nk)))
    hx = numpy.sort(fracs, axis=0)[: len(nk) - n_trim].sum(axis=0) / (3. * L)
    if len(nk) == 0:  # no read has any mutation (e.g. one unmutated clone): no shape to estimate
        hx = numpy.zeros(len(N_all) - 1)
    return nk, N_all, hx

def stage1_rest(nk, hx, tseq):
    hx = numpy.maximum(hx, 1e-6)
    pbs = [pb for pb in nk if nk[pb][1].sum() >= args.min_count]
    out = {}
    if len(pbs) == 0:
        return out, hx
    classes = {'all' : pbs}
    if args.h_by_base and tseq is not None:
        classes = collections.defaultdict(list)
        for pb in pbs:
            classes[tseq[pb[0]]].append(pb)
    for cname, cpbs in classes.items():
        chx = hx
        if cname != 'all':
            cl = [pb for pb in nk if tseq[pb[0]] == cname]
            cfr = numpy.array([nk[pb][1] / numpy.maximum(nk[pb][0], 1) for pb in cl])
            ntr = max(1, int(0.01 * len(cl)))
            chx = numpy.maximum(numpy.sort(cfr, axis=0)[: len(cl) - ntr].sum(axis=0) / (3. * max(1, len(set(p for p, _ in cl)))), 1e-6)
        stage1_fit(nk, cpbs, chx, out)
    return out, hx

def stage1_fit(nk, pbs, hx, out):
    N = numpy.array([nk[pb][0] for pb in pbs])
    K = numpy.array([nk[pb][1] for pb in pbs])
    fit = grid_fit(N, K, hx, range(args.max_snps))  # the offset can start at x = j: a multi-snp allele's reads carry its other snps, so they start at x = Nsnp - 1
    for i, pb in enumerate(pbs):
        out[pb] = {'count' : int(K[i].sum()), 'rho' : float(fit['rho'][i]), 'lr' : float(fit['lr'][i]), 'w0' : float(fit['w0'][i]), 'w1' : float(fit['w1'][i]), 'c0' : float(fit['c0'][i]), 'c1' : float(fit['c1'][i]), 'jstart' : int(fit['jstart'][i])}

def pair_links(reads, s1, hx, xmax):  # pairs of (p, b) carried by the same reads far more often than independent SHM predicts
    pbs = sorted(s1)
    if len(pbs) < 2:
        return []
    ipb = {pb : i for i, pb in enumerate(pbs)}
    rows, cols = [], []
    for ir, (n, m) in enumerate(reads):
        for pb in m:
            if pb in ipb:
                rows.append(ir); cols.append(ipb[pb])
    M = scipy.sparse.csr_matrix((numpy.ones(len(rows)), (rows, cols)), shape=(len(reads), len(pbs)))
    O = (M.T @ M).toarray()
    xs = numpy.array([min(n, xmax) for n, _ in reads])
    w = numpy.array([s1[pb]['w0'] for pb in pbs])
    Q = 1 - numpy.exp(-numpy.outer(hx[xs], w))  # (reads, pbs): null probability of carrying each (p, b), at the read's total count
    for ir, (n, m) in enumerate(reads):  # a read not observed at p can't carry (p, b)
        for p in unobs(m):
            for ic in [ipb[pb] for pb in pbs if pb[0] == p]:
                Q[ir, ic] = 0.
    E = Q.T @ Q
    links = []
    iu = numpy.triu_indices(len(pbs), k=1)
    o, e = O[iu], numpy.maximum(E[iu], 1e-9)
    lr = 2 * (numpy.where(o > 0, o * numpy.log(numpy.maximum(o, 1e-9) / e), 0.) - (o - e))
    good = (o >= args.min_count) & (o >= 5 * e) & (lr >= args.min_lr)
    for i, j in zip(iu[0][good], iu[1][good]):
        if pbs[i][0] != pbs[j][0]:
            links.append((pbs[i], pbs[j], float(o[i * 0 + 0] if False else O[i, j]), float(E[i, j])))
    return links

def components(nodes, links):
    parent = {n : n for n in nodes}
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b, _, _ in links:
        parent[find(a)] = find(b)
    comps = collections.defaultdict(list)
    for n in nodes:
        comps[find(n)].append(n)
    return list(comps.values())

def allele_prob(fo, x, hx):  # probability that a read with base b at p and x other mutations got b from the allele rather than SHM, from (p, b)'s single-position test fit
    x = numpy.minimum(x, len(hx) - 1)
    rho = fo['rho'] * (x >= fo.get('jstart', 0))
    s = 1 - numpy.exp(-fo['w1'] * hx[x])
    return rho / numpy.maximum(rho + (1 - rho) * s, 1e-12)

def group_positions(flagged, reads, s1=None, hx=None):  # greedy: link two (p, b) if the reads carrying both are at least half of the reads carrying the rarer one
    carriers = {pb : set(i for i, (n, m) in enumerate(reads) if pb in m) for pb in flagged}
    if args.weight_carriers:  # each carrier counts with its probability of carrying b from the allele (near 1 at low x, small at high x where SHM puts b there)
        wt = {pb : {i : float(allele_prob(s1[pb], reads[i][0] - 1, hx)) for i in carriers[pb]} for pb in flagged}
        def linked(pb, q):
            both = carriers[pb] & carriers[q]
            return all(sum(wt[r][i] for i in both) >= 0.5 * sum(wt[r].values()) for r in [pb, q])
    else:
        def linked(pb, q):
            return len(carriers[pb] & carriers[q]) >= 0.5 * max(len(carriers[pb]), len(carriers[q]))  # max, not min: within one allele's reads, every hot spot's carriers are nearly all also carriers of the allele's snps
    groups = []
    for pb in sorted(flagged, key=lambda q: -len(carriers[q])):
        placed = False
        for grp in groups:
            if all(linked(pb, q) for q in grp) and pb[0] not in [q[0] for q in grp]:
                grp.append(pb)
                placed = True
                break
        if not placed:
            groups.append([pb])
    return groups

def stage3(S, reads, xmax, s1, hx):  # joint fit for group S
    Sset = set(S)
    Spos = set(p for p, _ in S)
    reads = [(n, m) for n, m in reads if not (unobs(m) & Spos)]  # reads not observed at one of S's positions are left out
    xs, ys = [], []
    totals = set(n for n, _ in reads)
    for n, m in reads:
        nS = len(Sset & m)
        if args.drop_top_bins and n - nS + len(Sset) not in totals:  # no read could carry all of S at this x
            continue
        xs.append(min(n - nS, xmax))
        ys.append(1. if nS == len(Sset) else 0.)
    xs, ys = numpy.array(xs), numpy.array(ys)
    n, k = bin_counts(xs, ys, xmax)
    def shm_part(lam):
        p = numpy.ones(xmax + 1)
        for pb in S:
            c = s1[pb]['c1']
            p *= c * (1 - numpy.exp(-lam * s1[pb]['w1'] * hx / c))
        return p
    def nll_model(rho, lam):
        return nll(rho + (1 - rho) * shm_part(lam), n, k)
    if args.stage3_null_w0:  # null: each position at its SHM-only rate w0; alternative as before
        p_null = numpy.ones(xmax + 1)
        for pb in S:
            c = s1[pb].get('c0', 1.)
            p_null *= c * (1 - numpy.exp(-s1[pb].get('w0', s1[pb]['w1']) * hx / c))
        l0 = nll(p_null, n, k)
        r = minimize_scalar(lambda rho: nll_model(rho, 1.), bounds=(0., 1.), method='bounded')
    elif args.stage3_refit:
        lgrid = numpy.exp(numpy.linspace(numpy.log(0.05), numpy.log(20), 41))
        l0 = min(nll_model(0., lam) for lam in lgrid)
        def best_over_lam(rho):
            return min(nll_model(rho, lam) for lam in lgrid)
        r = minimize_scalar(best_over_lam, bounds=(0., 1.), method='bounded')
    else:
        l0 = nll_model(0., 1.)
        r = minimize_scalar(lambda rho: nll_model(rho, 1.), bounds=(0., 1.), method='bounded')
    rho, l1 = r.x, min(r.fun, l0)
    curves = {'n' : n, 'k' : k, 'p0' : p_null if args.stage3_null_w0 else shm_part(1.), 'p1' : rho + (1 - rho) * shm_part(1.)} if args.plotdir is not None else {}
    n_with_none = sum(1 for _, m in reads if len(Sset & m) == 0)
    x0_ok = True
    if n[0] * rho >= 10:  # one-sided binomial: is k(0) consistent with share rho at x = 0? reject if below half of rho at the 1e-3 level
        from scipy.stats import binom
        x0_ok = binom.cdf(k[0], n[0], 0.5 * rho) > 1e-3
    return dict({'rho' : rho, 'lr' : 2 * (l0 - l1), 'n_all' : int(k.sum()), 'n_none' : n_with_none, 'n_reads' : len(reads), 'x0' : (int(k[0]), int(n[0])), 'x0_ok' : bool(x0_ok)}, **curves)

def template_test(allS, reads, xmax, hx):  # is the template present? reads carrying none of the new alleles' bases: share rho_A at every mutation level, vs only new-allele reads with all of S reverted by SHM, at rate (1 - exp(-w h(x)))^N
    N = len(allS)
    allpos = set(p for p, _ in allS)
    reads = [(n, m) for n, m in reads if not (unobs(m) & allpos)]
    if args.drop_top_bins:  # leave out reads at an x where no read could have all of the new alleles' bases
        totals = set(n for n, _ in reads)
        reads = [(n, m) for n, m in reads if n - len(allS & m) + N in totals]
    xs = numpy.array([min(n - len(allS & m), xmax) for n, m in reads])
    ys = numpy.array([1. if len(allS & m) == 0 else 0. for n, m in reads])
    n, k = bin_counts(xs, ys, xmax)
    def pnull(w): return (1 - numpy.exp(-w * hx)) ** N
    r0 = minimize_scalar(lambda lw: nll(pnull(math.exp(lw)), n, k), bounds=(-20, LW_MAX), method='bounded')
    def f1(par):
        rho, lw = par
        return nll(rho + (1 - rho) * pnull(math.exp(lw)), n, k)
    best = None
    for rho_start in [0.01, 0.1, 0.5, 0.9]:
        r1 = minimize(f1, [rho_start, r0.x], bounds=[(0., 1.), (-20, LW_MAX)], method='L-BFGS-B')
        if best is None or r1.fun < best.fun:
            best = r1
    curves = {'k' : k, 'p0' : pnull(math.exp(r0.x)), 'p1' : best.x[0] + (1 - best.x[0]) * pnull(math.exp(best.x[1]))} if args.plotdir is not None else {}
    return dict({'n' : n, 'rho' : best.x[0], 'lr' : 2 * (r0.fun - min(best.fun, r0.fun)), 'n_none' : int(k.sum()), 'w0' : math.exp(r0.x), 'w1' : math.exp(best.x[1])}, **curves)  # w0, w1: the w of each fit (fitted separately)

def call_alleles(template, tseq, reads, depth=0):
    xmax = max(n for n, _ in reads) if len(reads) > 0 else 0
    if len(reads) < 50:
        return [], True
    s1, hx = stage1(reads, xmax, tseq=tseq)
    flagged = [pb for pb, fo in s1.items() if fo['rho'] >= args.min_rho / 2 and fo['lr'] >= args.min_lr_candidate and tseq[pb[0]] != pb[1]]
    if args.debug:
        for pb in sorted(s1, key=lambda q: -s1[q]['lr'])[:8]:
            fo = s1[pb]
            print('%s  %s %3d %s  count %5d  rho %.3f  lr %8.1f  %s' % ('  ' * depth, template, pb[0], pb[1], fo['count'], fo['rho'], fo['lr'], 'FLAG' if pb in flagged else ''))
    if args.plotdir is not None:
        rtag, rtitle = 'round%d-' % (depth + 1), 'round %d (%d reads%s): ' % (depth + 1, len(reads), ', those not closer to a new allele found in round 1' if depth > 0 else '')
        protoplots.h_plot(args.plotdir, template, PLOT_STASH['hx_raw'], hx, PLOT_STASH['N_all'], tag=rtag, ttag=rtitle)
        plot_stage1(template, tseq, s1, hx, flagged, PLOT_STASH['nk'], len(reads), rtag, rtitle)
    groups = [g for g in group_positions(flagged, reads, s1=s1, hx=hx) if len(g) <= args.max_snps]
    groups = [g for g in groups if len(g) > 1 or (s1[g[0]]['lr'] >= args.min_lr and s1[g[0]]['rho'] >= args.min_rho)]  # a single position has no co-occurrence to back it up, so it needs the full threshold on its own
    new_alleles = []
    keep_template = True
    for S in groups:
        s3 = stage3(S, reads, xmax, s1, hx)
        if args.debug:
            print('%s  group %s: rho %.3f lr %.1f  (%d all, %d none, of %d)' % ('  ' * depth, ' '.join('%d%s' % pb for pb in sorted(S)), s3['rho'], s3['lr'], s3['n_all'], s3['n_none'], s3['n_reads']))
        all_groups.append({'template' : template, 'depth' : depth, 'snps' : sorted(S), 'rho' : s3['rho'], 'lr' : s3['lr'], 'min_s1_lr' : min(s1[pb]['lr'] for pb in S), 'min_s1_rho' : min(s1[pb]['rho'] for pb in S)})
        if args.plotdir is not None:
            ok3 = s3['rho'] >= args.min_rho and s3['lr'] >= args.min_lr
            protoplots.fit_plot(args.plotdir, protoplots.sanitize(template), rtag + 'stage3-' + '.'.join('%d%s' % pb for pb in sorted(S)), template,
                                '%s: ' % template + rtitle + 'group test, group %s (%d of %d reads have all of its bases)' % (' '.join('%d%s' % pb for pb in sorted(S)), s3['n_all'], s3['n_reads']),
                                s3['n'], s3['k'], s3['p0'], s3['p1'],
                                ['rho  %.3f  (min %.2f)' % (s3['rho'], args.min_rho), 'LR   %.1f  (min %.0f)' % (s3['lr'], args.min_lr), 'reads with all bases: %d' % s3['n_all'], '',
                                 'w per position (fitted in the single-position test):', '  pos  with rho = 0 / rho free'] + ['  %d%s  %.3g / %.3g' % (pb[0], pb[1], s1[pb].get('w0', s1[pb]['w1']), s1[pb]['w1']) for pb in sorted(S)],
                                ('NEW ALLELE: rho >= %.2f and LR >= %.0f' % (args.min_rho, args.min_lr)) if ok3 else ('no new allele: ' + ('rho %.3f < %.2f' % (s3['rho'], args.min_rho) if s3['rho'] < args.min_rho else 'LR %.1f < %.0f' % (s3['lr'], args.min_lr))),
                                'fraction of reads with $\\bf{all}$ of the group\'s bases', 'group test: group %s (a new allele if called)' % ' '.join('%d%s' % pb for pb in sorted(S)),
                                null_label='SHM only (rho = 0), each position at its w fitted with rho = 0' if args.stage3_null_w0 else 'SHM only (rho = 0)',
                                alt_label='share rho, plus SHM at each position\'s w fitted with rho free (a separate fit)' if args.stage3_null_w0 else 'share rho, plus the same SHM')
        if s3['rho'] < args.min_rho or s3['lr'] < args.min_lr:
            continue
        if s3['n_all'] < args.min_carriers:
            continue
        if args.x0_check and not s3['x0_ok']:
            if args.debug:
                print('%s    rejected by x = 0 check: %d of %d at x = 0, rho %.3f' % ('  ' * depth, s3['x0'][0], s3['x0'][1], s3['rho']))
            continue
        if args.consensus_extend:
            Sset = set(S)
            carrier_reads = [(n, m) for n, m in reads if Sset <= m]
            carriers = [m for n, m in carrier_reads]
            if len(carriers) >= 10:
                if args.weight_carriers:  # each carrier counts with its probability of being the new allele's, from the group's rho in the group test and its positions' SHM rates
                    xs = numpy.minimum(numpy.array([n - len(S) for n, _ in carrier_reads]), len(hx) - 1)
                    shm = numpy.ones(len(xs))
                    for pb in S:
                        shm *= 1 - numpy.exp(-s1[pb]['w1'] * hx[xs])
                    cw = s3['rho'] / numpy.maximum(s3['rho'] + (1 - s3['rho']) * shm, 1e-12)
                else:
                    cw = numpy.ones(len(carriers))
                bcount = collections.defaultdict(collections.Counter)
                n_unobs = collections.Counter()
                for m, w in zip(carriers, cw):
                    for p, b in m:
                        bcount[p][b] += w
                    for p in unobs(m):
                        n_unobs[p] += w
                Spos = set(p for p, _ in S)
                extra = [(p, c.most_common(1)[0][0]) for p, c in bcount.items() if p not in Spos and c.most_common(1)[0][1] >= 0.6 * (sum(cw) - n_unobs[p])]
                if args.debug and extra:
                    print('%s    consensus of %d carriers adds %s' % ('  ' * depth, len(carriers), ' '.join('%d%s' % pb for pb in sorted(extra))))
                S = sorted(set(S) | set(extra))
        nseq = list(tseq)
        for p, b in S:
            nseq[p] = b
        new_alleles.append({'template' : template, 'snps' : sorted(S), 'seq' : ''.join(nseq), 'rho' : s3['rho'], 'lr' : s3['lr']})
    # template: share of reads carrying none of any new allele's bases, against that expected from the new alleles' reads with all their snps reverted (ignored: small)
    if len(new_alleles) > 0:
        allS = set(pb for na in new_alleles for pb in na['snps'])
        tt = template_test(allS, reads, xmax, hx)
        keep_template = tt['n'].sum() == 0 or (tt['rho'] >= args.min_rho and tt['lr'] >= args.min_lr)  # no usable reads (--drop-top-bins leaves none when no read has x + N mutations): no evidence against the template, so keep it
        if args.plotdir is not None:
            protoplots.fit_plot(args.plotdir, protoplots.sanitize(template), rtag + 'template-test', template,
                                '%s: ' % template + rtitle + 'template test (%d reads have none of the new alleles\' bases)' % tt['n_none'], tt['n'], tt['k'], tt['p0'], tt['p1'],
                                ['rho_template  %.3f  (min %.2f)' % (tt['rho'], args.min_rho), 'LR            %.1f  (min %.0f)' % (tt['lr'], args.min_lr), 'new alleles: %s' % ', '.join('+' + '.'.join('%d%s' % pb for pb in na['snps']) for na in new_alleles),
                                 '', 'The two lines are separate fits,', 'each with its own w:', '  template absent   w = %.3g' % tt['w0'], '  template present  w = %.3g' % tt['w1']],
                                'TEMPLATE KEPT: rho_template >= %.2f and LR >= %.0f' % (args.min_rho, args.min_lr) if keep_template else 'TEMPLATE REMOVED: rho_template < %.2f or LR < %.0f' % (args.min_rho, args.min_lr), 'fraction of reads with $\\bf{none}$ of the new alleles\' bases',
                                'template test: is the template present, or are its reads new-allele reads with all SNPs reverted by SHM?',
                                null_label='template absent (rho_template = 0): new-allele reads with every SNP reverted by SHM, w = %.3g' % tt['w0'],
                                alt_label='template present, fitted separately: rho_template = %.3f, w = %.3g' % (tt['rho'], tt['w1']))
        if args.debug:
            print('%s  template %s: rho %.3f lr %.1f (%d reads with none of the new bases)  %s' % ('  ' * depth, template, tt['rho'], tt['lr'], tt['n_none'], 'keep' if keep_template else 'remove'))
    if depth + 1 < args.n_rounds and len(new_alleles) > 0:  # move each new allele's reads to it, then look again in each allele's reads
        assigned = {}  # each read goes to whichever allele it's closest to (the template, or a new allele): distance to new allele B = n - 2 |S & m| + |S|
        for i, (n, m) in enumerate(reads):
            best, bestdist = None, n
            for na in new_alleles:
                Sset = set(na['snps'])
                dist = n - 2 * len(Sset & m) + len(set(pb for pb in Sset if pb[0] not in unobs(m)))  # positions where the read isn't observed don't count
                if dist < bestdist or (dist == bestdist and best is not None and len(Sset) > len(best['snps'])):
                    best, bestdist = na, dist
            if best is not None:
                assigned[i] = best
        t_reads = [reads[i] for i in range(len(reads)) if i not in assigned]
        extra = []
        def relative_to(m, Sset, nseq):  # read's mutations relative to the new allele: those outside S, plus S positions where the read has the template's base
            Spos = set(p for p, _ in Sset)
            rel = set(pb for pb in m if pb not in Sset)
            mpos = set(p for p, _ in m)
            rel |= set((p, tseq[p]) for p in Spos if p not in mpos and p not in unobs(m))
            return Read(rel, unobs(m))
        for na in new_alleles:
            Sset = set(na['snps'])
            na_reads = [(len(relative_to(m, Sset, na['seq'])) + n - len(m), relative_to(m, Sset, na['seq'])) for i, (n, m) in enumerate(reads) if assigned.get(i) is na]  # n - len(m): the read's mutations at positions where it isn't observed
            sub, keep_na = call_alleles(template + '|' + '.'.join('%d%s' % pb for pb in na['snps']), na['seq'], na_reads, depth=depth + 1)
            if not keep_na:  # within this new allele's reads, the template test says this allele itself is absent: its reads are all from the sub-alleles
                na['drop'] = True
            Spos = set(p for p, _ in Sset)
            if args.keep_snp_changes:  # a sub-allele may change one of S's bases (to the template's, or a third): its snps relative to the template come from its sequence
                for s in sub:
                    s['snps'] = [(p, b) for p, b in enumerate(s['seq']) if b != tseq[p]]
                sub = [s for s in sub if len(s['snps']) > 0]
            else:
                sub = [s for s in sub if not any(p in Spos for p, _ in s['snps'])]  # a sub-allele that changes one of S's positions is a partial of the template, not a new allele
                for s in sub:
                    s['snps'] = sorted(set(s['snps']) | Sset)
            extra += sub
        if keep_template:
            sub, _ = call_alleles(template, tseq, t_reads, depth=depth + 1)
            extra += [s for s in sub if s['seq'] not in [n['seq'] for n in new_alleles]]
        new_alleles += [e for e in extra if e['seq'] not in [n['seq'] for n in new_alleles]]
    # a new allele that round 2 found to be absent (its reads all carry a sub-allele's extra snps) goes; one with its own reads stays, as a nested allele would
    new_alleles = [na for na in new_alleles if not na.get('drop')]
    # two new alleles with the same snp positions but a different base at one of them are one allele's reads with SHM at that position: keep the larger rho
    kept = []
    for na in sorted(new_alleles, key=lambda a: -a['rho']):
        pos = set(p for p, _ in na['snps'])
        if any(pos == set(p for p, _ in k['snps']) for k in kept):
            continue
        kept.append(na)
    new_alleles = kept
    return new_alleles, keep_template

def plot_stage1(template, tseq, s1, hx, flagged, nk, nreads, rtag, rtitle):  # single-position test plot for each flagged (position, base), at most 20 per template (largest LR)
    for pb in sorted(flagged, key=lambda q: -s1[q]['lr'])[:20]:
        fo = s1[pb]; n, k = nk[pb]
        step = (numpy.arange(len(hx)) >= fo['jstart']).astype(float)
        p0 = 1 - numpy.exp(-fo['w0'] * hx)
        p1 = fo['rho'] * step + (1 - fo['rho'] * step) * (1 - numpy.exp(-fo['w1'] * hx))
        ok = fo['rho'] >= args.min_rho and fo['lr'] >= args.min_lr
        protoplots.fit_plot(args.plotdir, protoplots.sanitize(template), rtag + 'stage1-%d%s' % pb, template,
                            '%s: ' % template + rtitle + 'single-position test, position %d, base %s (template base %s)' % (pb[0], pb[1], tseq[pb[0]]), n, k, p0, p1,
                            ['rho  %.3f  (flag: >= %.2f)' % (fo['rho'], args.min_rho / 2), 'LR   %.1f  (flag: >= %.0f; alone: >= %.0f)' % (fo['lr'], args.min_lr_candidate, args.min_lr),
                             'w (rho = 0) %.2f, w (rho free) %.2f' % (fo['w0'], fo['w1']), 'rho applies from x = %d' % fo['jstart'], 'reads with %s at %d: %d of %d' % (pb[1], pb[0], fo['count'], nreads)],
                            'FLAGGED (rho >= %.2f, LR >= %.0f): goes to\nstage 2 grouping. %s' % (args.min_rho / 2, args.min_lr_candidate, 'Strong enough to be\ncalled alone (rho >= %.2f, LR >= %.0f).' % (args.min_rho, args.min_lr) if ok else 'Needs other positions\nin the same reads to be called.'),
                            'fraction of reads $\\bf{with}$ %s at %d' % (pb[1], pb[0]), 'single-position test: position %d, base %s' % pb,
                            null_label='SHM only (rho = 0), w = %.3g' % fo['w0'],
                            alt_label='share rho = %.3f from x = %d, plus SHM, w = %.3g (a separate fit)' % (fo['rho'], fo['jstart'], fo['w1']))

def sample_uids():  # every read, or the random subsample --subsample (the same one in the new-allele search, the link and the neighbour test)
    left_out = set(rec.get('even_filter', {}).get('left_out', []))  # reads checks/even_filter.py left out: drawn as if present, then dropped, so the subsample is the unfiltered one less those reads
    uids = sorted(set(rec['spans'] if args.spans is not None else rec['reads']) | left_out)  # --spans: every read, not just those main kept
    if args.subsample is not None and args.subsample < len(uids):
        numpy.random.seed(args.seed)
        uids = sorted(numpy.random.choice(uids, size=args.subsample, replace=False))
    return [u for u in uids if u not in left_out]

all_groups = []  # every group that reached the group test, for threshold scans
uids = sample_uids()
reads_by_gene = load_reads(uids)
def reads_by_allele(gene_alleles):  # each read relative to whichever allele it's closest to (its template, or one of the template's new alleles), so that alleles' SNPs aren't counted as SHM
    out = collections.defaultdict(list)
    for gene, rl in reads_by_gene.items():
        for n, m in rl:
            best, bestdist = None, n
            for na in gene_alleles.get(gene, []):
                Sset = set(tuple(pb) for pb in na['snps'])
                dist = n - 2 * len(Sset & m) + len(set(pb for pb in Sset if pb[0] not in unobs(m)))
                if dist < bestdist:
                    best, bestdist = na, dist
            if best is None:
                out[gene].append((n, m))
                continue
            Sset = set(tuple(pb) for pb in best['snps'])
            mpos = set(p for p, _ in m)
            rel = set(pb for pb in m if pb not in Sset) | set((p, glseqs[gene][p]) for p, _ in Sset if p not in mpos and p not in unobs(m))
            out[gene + '|' + '.'.join('%d%s' % tuple(pb) for pb in best['snps'])].append((len(rel) + n - len(m), Read(rel, unobs(m))))
    return out
def move_to_closest_template(first):  # each read to the template whose alleles (the template, or a first-pass new allele of it) are closest, if strictly closer than its own
    templates = sorted(reads_by_gene)
    def window(g):
        ex = rec['counts'].get(g, {}).get('n_bases_to_exclude', {'5p' : 0, '3p' : 0})
        return ex['5p'] or 0, len(glseqs[g]) - (ex['3p'] or 0)
    moved = collections.defaultdict(list)
    n_moved = 0
    for T in templates:
        tseq = glseqs[T]
        lo, hi = window(T)
        nbrs = []  # (other template G, positions where G differs from T, positions where the allele differs from T)
        for G in templates:
            gseq = glseqs[G]
            if G == T or len(gseq) != len(tseq):
                continue
            DG = [(p, gseq[p]) for p in range(lo, hi) if gseq[p] != tseq[p]]
            for aseq in [gseq] + [na['seq'] for na in first.get(G, [])]:
                DA = [(p, aseq[p]) for p in range(lo, hi) if aseq[p] != tseq[p]]
                if 0 < len(DA) <= args.max_snps:
                    nbrs.append((G, DG, DA))
        keep = []
        for n, m in reads_by_gene[T]:
            md, u = dict(m), unobs(m)
            best, bestdelta = None, 0
            for G, DG, DA in nbrs:
                delta = sum((1 if md.get(p, tseq[p]) == tseq[p] else -1 if md.get(p, tseq[p]) == a else 0) for p, a in DA if p not in u)
                if delta < bestdelta:
                    best, bestdelta = (G, DG), delta
            if best is None:
                keep.append((n, m)); continue
            G, DG = best  # the read relative to G: G's base wherever G differs from T
            Gpos = set(p for p, _ in DG)
            rel = set(pb for pb in m if pb[0] not in Gpos) | set((p, md.get(p, tseq[p])) for p, g in DG if p not in u and md.get(p, tseq[p]) != g)
            dn = sum((1 if md.get(p, tseq[p]) == tseq[p] else -1 if md.get(p, tseq[p]) == g else 0) for p, g in DG if p not in u)
            moved[G].append((n + dn, Read(rel, u)))
            n_moved += 1
        reads_by_gene[T] = keep
    for G, rl in moved.items():
        reads_by_gene[G] += rl
    print('  moved %d reads to a closer template' % n_moved)
if args.pooled_h:  # first pass with each template's own h(x), only to find the new alleles; then pooled h(x) from every read relative to its closest allele
    plotdir, args.plotdir = args.plotdir, None
    first = {gene : call_alleles(gene, glseqs[gene], reads_by_gene[gene])[0] for gene in sorted(reads_by_gene)}
    args.plotdir = plotdir
    del all_groups[:]
    if args.cross_closest:
        move_to_closest_template(first)
    set_pooled_h(reads_by_allele(first))

result = {'genes' : {}, 'groups' : all_groups, 'n_reads' : len(uids)}
if len(POOLED_H) > 0:  # the pooled h(x) the fits used, so the link and the neighbour test can use the same one (--proto-pooled-h there)
    result['pooled_h'] = {k : [float(x) for x in v] for k, v in POOLED_H.items()}
    result['pooled_h_max_n_mutes'] = args.max_n_mutes  # the cap on the reads it was measured from
if args.rho_floor_quantile is not None:  # first pass: single-position test on every gene, for the sample's background distribution of rho
    all_rho = []
    for gene in sorted(reads_by_gene):
        if len(reads_by_gene[gene]) < 50:
            continue
        s1, _ = stage1(reads_by_gene[gene], max(n for n, _ in reads_by_gene[gene]))
        all_rho += [fo['rho'] for fo in s1.values()]
    if len(all_rho) > 0:
        floor = float(numpy.quantile(all_rho, args.rho_floor_quantile))
        print('  rho floor: %.3f (quantile %.3f of %d (gene, position, base)), --min-rho was %.3f' % (floor, args.rho_floor_quantile, len(all_rho), args.min_rho))
        args.min_rho = max(args.min_rho, floor)
        result['rho_floor'] = floor
for gene in sorted(reads_by_gene):
    new_alleles, keep_template = call_alleles(gene, glseqs[gene], reads_by_gene[gene])
    result['genes'][gene] = {'n_reads' : len(reads_by_gene[gene]), 'keep_template' : keep_template, 'new' : new_alleles}
    if args.debug:
        print('%s  %d reads  keep %s  new: %s' % (gene, len(reads_by_gene[gene]), keep_template, ' '.join('+' + '.'.join('%d%s' % pb for pb in na['snps']) for na in new_alleles)))
if args.plotdir is not None:
    if len(rec.get('groups', [])) > 0:
        gs = [len(g) for g in rec['groups']]
        used = [len(g) if args.keep_clone_reads else sum(1 for u in g if u in chosen) for g in rec['groups']]
        protoplots.collapse_plot(args.plotdir, gs, used, 'every read kept, shared positions not observed' if args.keep_clone_reads else 'main\'s keep rule')
    protoplots.write_index(args.plotdir, 'new-allele search', 'Per template: h(x); single-position test for the flagged (position, base), at most 20, largest LR first; group test for each group of positions; and the template test when a new allele was called. Templates with a new allele, or removed, come first. The link and the neighbour test write theirs to <a href="link/index.html">link/</a> and <a href="i1/index.html">i1/</a> when given --plotdir there. Run: %s' % ' '.join(sys.argv[1:]),
                          summaries={g : (len(gfo['new']) + (not gfo['keep_template']), '%d reads; new alleles: %s; template %s' % (gfo['n_reads'], ', '.join('+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps']) for na in gfo['new']) or 'none', 'kept' if gfo['keep_template'] else 'REMOVED')) for g, gfo in result['genes'].items()})
if args.outfname is not None:
    json.dump(result, open(args.outfname, 'w'), default=lambda o: o.item() if hasattr(o, 'item') else str(o))
