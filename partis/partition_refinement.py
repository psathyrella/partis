"""Post-partition refinement by locus-appropriate operators.

Pipeline-agnostic module: operates on a partition (list of clusters, each a list
of uids) plus per-sequence annotations and SW naives, and returns a refined
partition. Usable after any partis partition (standard or disjoint grouping).

Which operators run is decided by the locus, resolved before any of them, because
each operator is built on a signal only its locus carries. D-gene presence is the
fallback when no locus is supplied, and a disagreement between the two only warns:

  HEAVY  split_on_naive_identity    sw naive agreement (N is no base) proposes, shared mutations veto
         merge_on_naive_similarity  naive hamming proposes, mutation fingerprint
                                    validates, junction guards
  LIGHT  split_on_shared_descent    weighted shared-descent test against a
                                    repertoire-sourced null

Heavy splits then merges; light splits only. The two columns share no operator.

Entry point: refine_partition(); its defaults run with singleton-skip and the
junction guard. Driven by the run-partition-refine-jobs action (and the
integrated --partition-refine flag), which run run_jobs() over the disjoint groups.
"""
import bisect
import contextlib
import csv
import gc
import io
import itertools
import json
import math
import os
import random
import struct
import tempfile
import time
from collections import Counter, defaultdict, namedtuple
import numpy as np
from scipy import sparse
from scipy.special import bdtrc

# block sizes for vectorized pair work: memory bounds only, output is identical at any value
HAMMING_PAIR_BLOCK = 100000  # naive pairs per hamming_frac_rows call, bounds its per-call temporaries
CROSS_PAIRS_BLOCK_ENTRIES = 10000000  # uid pairs per block of the shared-mutation product, and mutation entries per exact-count gather
MERGE_NULL_DRAW_CHUNK = 10000  # null draws per batched naive distance computation
SHARED_DESCENT_SCAN_BLOCK_CELLS = 2000000  # (uid, uid) cells per block of the shared-descent scan, and spill records per read

N_BASE = 'N'
N_BYTE = ord(N_BASE)


def load_hmm_naives(hmm_annotation_path, sw_naives=None):
    """Load per-sequence naive from HMM annotations, stripping fv_insertion padding.
    Falls back to SW naive if HMM naive length does not match after stripping."""
    with open(hmm_annotation_path) as f:
        data = json.load(f)
    uid_naives = {}
    n_replaced = 0
    n_fallback = 0
    for evt in data['events']:
        fv_len = len(evt.get('fv_insertion', ''))
        core_naive = evt['naive_seq'][fv_len:]
        for uid in evt['unique_ids']:
            if sw_naives is not None and uid in sw_naives:
                if len(core_naive) == len(sw_naives[uid]):
                    uid_naives[uid] = core_naive
                    n_replaced += 1
                else:
                    uid_naives[uid] = sw_naives[uid]
                    n_fallback += 1
            else:
                uid_naives[uid] = core_naive
                n_replaced += 1
    print('  HMM naives: %d replaced, %d fell back to SW (length mismatch)' % (n_replaced, n_fallback))
    return uid_naives


def load_true_partition(simu_path):
    with open(simu_path) as f:
        data = json.load(f)
    families = {}
    events = data['events'] if isinstance(data, dict) else data
    for evt in events:
        if evt.get('invalid'):
            continue
        families.setdefault(evt['reco_id'], []).extend(evt['unique_ids'])
    return list(families.values())


def hamming_frac(s1, s2):
    n = min(len(s1), len(s2))
    if n == 0:
        return 1.0
    compared = 0
    diffs = 0
    for a, b in zip(s1[:n], s2[:n]):
        if a == N_BASE or b == N_BASE:
            continue
        compared += 1
        if a != b:
            diffs += 1
    return diffs / compared if compared > 0 else 1.0


def encode_naives(naives):
    """(n, max len) uint8 rows of <naives>, padded with N (None is all N), for hamming_frac_rows."""
    enc = np.full((len(naives), max([len(s) for s in naives if s is not None], default=0)), N_BYTE, dtype=np.uint8)
    for i, s in enumerate(naives):
        if s:
            enc[i, :len(s)] = np.frombuffer(s.encode(), dtype=np.uint8)
    return enc


def hamming_frac_rows(enc, ia, ib):
    """hamming_frac between rows ia[k] and ib[k] of encode_naives output, for each k."""
    a, b = enc[ia], enc[ib]
    valid = (a != N_BYTE) & (b != N_BYTE)
    compared, diffs = valid.sum(axis=1), ((a != b) & valid).sum(axis=1)
    out = np.ones(len(ia))
    np.divide(diffs, compared, out=out, where=compared > 0)
    return out


def get_mutations(seq, naive):
    if len(seq) != len(naive):  # zip would silently truncate a frame mismatch
        raise Exception('seq (%d) and naive (%d) different lengths' % (len(seq), len(naive)))
    muts = set()
    for i, (s, n) in enumerate(zip(seq, naive)):
        if s != n and s != N_BASE and n != N_BASE:
            muts.add(i)
    return muts


def jaccard(muts1, muts2):
    if len(muts1) == 0 and len(muts2) == 0:
        return 0.0
    shared = len(muts1 & muts2)
    union = len(muts1 | muts2)
    return shared / union if union > 0 else 0.0


def get_mutations_with_base(seq, naive):
    return mutations_with_base_rows([seq], [naive])[0]


def mutations_with_base_rows(seqs, naives, block=20000):
    """Per (seq, naive), {position: seq base} where the two differ and neither is N, <block> rows of one length at a time."""
    out = [None] * len(seqs)
    by_len = defaultdict(list)
    for i, (seq, naive) in enumerate(zip(seqs, naives)):
        if len(seq) != len(naive):
            raise Exception('seq (%d) and naive (%d) different lengths' % (len(seq), len(naive)))
        by_len[len(seq)].append(i)
    for seq_len, idx in by_len.items():
        for start in range(0, len(idx), block):
            rows = idx[start : start + block]
            s, n = [np.frombuffer(''.join([x[i] for i in rows]).encode('ascii'), dtype=np.uint8).reshape(len(rows), seq_len) for x in (seqs, naives)]
            irow, pos = np.nonzero((s != n) & (s != N_BYTE) & (n != N_BYTE))
            bases, pos = s[irow, pos].tobytes().decode('ascii'), pos.tolist()
            first = 0
            for i, last in zip(rows, np.cumsum(np.bincount(irow, minlength=len(rows))).tolist()):
                out[i] = dict(zip(pos[first:last], bases[first:last]))
                first = last
    return out


NAIVE_THRESHOLD_FALLBACK = 0.01  # used only when no cluster is big enough to fit a threshold on


def upper_triangle_pair_blocks(n, block):
    """(ia, ib) index arrays covering every i < j < n in np.triu_indices order, about <block> pairs at a time."""
    ia, ib, n_pairs = [], [], 0
    for i in range(n - 1):
        ia.append(np.full(n - 1 - i, i))
        ib.append(np.arange(i + 1, n))
        n_pairs += n - 1 - i
        if n_pairs >= block or i == n - 2:
            yield np.concatenate(ia), np.concatenate(ib)
            ia, ib, n_pairs = [], [], 0


def all_pair_hammings(naives):
    """hamming_frac of every unordered pair of <naives>, as one array."""
    enc = encode_naives(naives)
    return np.concatenate([hamming_frac_rows(enc, ia, ib) for ia, ib in upper_triangle_pair_blocks(len(naives), HAMMING_PAIR_BLOCK)])


def within_cluster_naive_hammings(partition, uid_sw_naives):
    """hamming_frac of every pair of distinct sw naives in a cluster, one array per cluster."""
    within_hammings = []
    for cluster in partition:
        if len(cluster) < 3:
            continue
        # dedup by sequence, so pairs of identical naives contribute nothing: the quantile below is
        # fitted on the naives that disagree, not on every within-cluster pair
        unique_naives = list(set(uid_sw_naives[uid] for uid in cluster if uid in uid_sw_naives))
        if len(unique_naives) < 2:
            continue
        within_hammings.append(all_pair_hammings(unique_naives))
    return within_hammings


def naive_threshold_from_hammings(within_hammings):
    """Naive threshold fitted on the arrays from within_cluster_naive_hammings()."""
    if len(within_hammings) == 0:
        from partis import utils
        print('  %s no within-cluster naive pairs, so the merge threshold falls back to %.3f rather than being fitted' % (utils.wrnstr(), NAIVE_THRESHOLD_FALLBACK), flush=True)
        return NAIVE_THRESHOLD_FALLBACK
    within_hammings = np.concatenate(within_hammings)
    n = len(within_hammings)
    i_median, i_p90 = n // 2, min(int(n * 0.90), n - 1)
    within_hammings.partition([i_median, i_p90])  # puts these two order statistics where a full sort would
    p90 = float(within_hammings[i_p90])  # a plain float, so the cache's repr() round trips
    print('  within-cluster SW naive hamming (%d pairs):' % n)
    print('    median: %.4f, p90: %.4f, max: %.4f' % (
        within_hammings[i_median], p90, within_hammings.max()))
    print('  adaptive naive threshold (p90): %.4f' % p90)
    return p90


def estimate_naive_threshold(partition, uid_sw_naives):
    return naive_threshold_from_hammings(within_cluster_naive_hammings(partition, uid_sw_naives))


def get_fragment_naive(uids, uid_sw_naives):
    """Sw naive most members carry within the largest group of agreeing naives, or None if unavailable."""
    naive_counts = defaultdict(int)
    for uid in uids:
        if uid in uid_sw_naives:
            naive_counts[uid_sw_naives[uid]] += 1
    if not naive_counts:
        return None
    keys = compatible_naive_keys(naive_counts)
    key_counts = defaultdict(int)  # naives of one group count together, in first seen order
    for naive, n_members in naive_counts.items():
        key_counts[keys[naive]] += n_members
    largest = max(key_counts, key=key_counts.get)
    return max((naive for naive in naive_counts if keys[naive] == largest), key=naive_counts.get)


def get_fragment_vdj(uids, uid_rearr_features):
    """Modal (v, d, j) gene triple over a fragment's members, or None if unavailable."""
    counts = defaultdict(int)
    for uid in uids:
        feat = uid_rearr_features.get(uid) if uid_rearr_features is not None else None
        if feat is not None and feat.get('vdj') is not None:
            counts[feat['vdj']] += 1
    if len(counts) == 0:
        return None
    return max(counts, key=counts.get)


def get_fragment_junction(uids, uid_rearr_features):
    """Modal (v_3p_del, j_5p_del) over a fragment's members, or None if unavailable."""
    counts = defaultdict(int)
    for uid in uids:
        feat = uid_rearr_features.get(uid) if uid_rearr_features is not None else None
        if feat is None:
            continue
        key = (feat.get('v_3p_del'), feat.get('j_5p_del'))
        if key[0] is None or key[1] is None:
            continue
        counts[key] += 1
    if len(counts) == 0:
        return None
    return max(counts, key=counts.get)


def get_cluster_fingerprint(uids, uid_to_muts_with_base):
    """Build mutation fingerprint for a cluster.

    Returns (fingerprint, n_with_muts), where fingerprint is
    {position: {base: count}} over the cluster's members and n_with_muts is how
    many of them carried any mutations. Positions mutated by multiple members
    with the same base are strong fingerprint positions.
    """
    fingerprint = defaultdict(lambda: defaultdict(int))
    n_with_muts = 0
    for uid in uids:
        muts = uid_to_muts_with_base.get(uid)
        if muts is None:
            continue
        n_with_muts += 1
        for pos, base in muts.items():
            fingerprint[pos][base] += 1
    return fingerprint, n_with_muts


# floor on the strong-position vote count, so a small fragment can't trivially dominate its own fingerprint
FINGERPRINT_MIN_COUNT_FLOOR = 2


def first_carriers(frag_uids, uid_to_muts_with_base):
    """{(pos, base): first uid in <frag_uids> that carries it}."""
    first = {}
    for uid in frag_uids:
        muts = uid_to_muts_with_base.get(uid)
        if muts is not None:
            for entry in muts.items():
                if entry not in first:
                    first[entry] = uid
    return first


# shared-mutation fraction at which a cross-fragment pair certifies common descent
EJ_SAME_FAMILY_FLOOR = 0.10


def _union_find(n):
    """(find, union) over n indices, with path halving."""
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    return find, union


def snap_unsupported(groups):
    """Absorb each one-member naive group into the nearest corroborated (>= 2 member) group.
    Returns (groups, n_members_snapped); no-op unless some group is corroborated and some is not."""
    supported = [g for g in groups if len(g[1]) >= 2]
    if len(supported) == 0 or len(supported) == len(groups):
        return groups, 0
    out = dict((nv, list(mem)) for nv, mem in supported)
    n_snapped = 0
    enc = encode_naives([nv for nv, _ in supported] + [nv for nv, mem in groups if len(mem) < 2])
    isup, iun = np.arange(len(supported)), len(supported)
    for nv, mem in groups:
        if len(mem) >= 2:
            continue
        dists = hamming_frac_rows(enc, np.full(len(supported), iun), isup).tolist()
        iun += 1
        # nearest wins at any distance, and the key reads the frozen list so order cannot matter
        best = supported[min(isup.tolist(), key=lambda k: (dists[k], -len(supported[k][1]), supported[k][0]))]
        out[best[0]].extend(mem)
        n_snapped += len(mem)
    return list(out.items()), n_snapped


def mutation_incidence(clusters):
    """(by_key, by_pos): 0/1 sparse matrices of each uid of <clusters> ((uids, uid_muts) each, one row
    per uid in order) against its (position, base) mutations and against its mutated positions. Each
    cluster has columns of its own. None when no uid carries a mutation."""
    rows, key_cols, pos_cols = [], [], []
    n_uids = n_keys = n_pos = 0
    for uids, uid_muts in clusters:
        key_idx, pos_idx = {}, {}
        for i_uid, uid in enumerate(uids, start=n_uids):
            for pos, base in uid_muts[uid].items():
                rows.append(i_uid)
                key_cols.append(n_keys + key_idx.setdefault((pos, base), len(key_idx)))
                pos_cols.append(n_pos + pos_idx.setdefault(pos, len(pos_idx)))
        n_uids, n_keys, n_pos = n_uids + len(uids), n_keys + len(key_idx), n_pos + len(pos_idx)
    if not rows:
        return None
    ones = np.ones(len(rows), dtype=np.int32)
    return (sparse.csr_matrix((ones, (rows, key_cols)), shape=(n_uids, n_keys)),
            sparse.csr_matrix((ones, (rows, pos_cols)), shape=(n_uids, n_pos)))


def shared_positions(by_pos, ia, ib, n_pos_max):
    """number of mutated positions shared by uids ia[k] and ib[k] (ia not empty), gathering at most
    CROSS_PAIRS_BLOCK_ENTRIES entries of by_pos per side at a time. <n_pos_max>: most mutated positions of any uid."""
    block = max(1, CROSS_PAIRS_BLOCK_ENTRIES // max(1, n_pos_max))
    return np.concatenate([np.asarray(by_pos[ia[s : s + block]].multiply(by_pos[ib[s : s + block]]).sum(axis=1)).ravel()
                           for s in range(0, len(ia), block)])


def _certified_in_batch(batch, ej_floor):
    """certified_fragment_pairs() of the (uids, frag_of_uid, uid_muts) clusters of <batch>, in shared products."""
    n_certified, frag_pairs = np.zeros(len(batch), dtype=np.int64), [set() for _ in batch]
    incidence = mutation_incidence([(uids, uid_muts) for uids, _, uid_muts in batch])
    if incidence is None:
        return list(zip(n_certified.tolist(), frag_pairs))
    by_key, by_pos = incidence
    clus = np.repeat(np.arange(len(batch)), [len(uids) for uids, _, _ in batch])
    frag = np.array([frag_of_uid[u] for uids, frag_of_uid, _ in batch for u in uids])
    n_frag = int(frag.max()) + 1
    clus_frag = clus * n_frag + frag
    pair_keys = set()  # certified (cluster, fragment, fragment), each as one int
    n_pos = np.diff(by_pos.indptr)
    n_pos_max = n_pos.max()
    block = max(1, CROSS_PAIRS_BLOCK_ENTRIES // len(frag))
    for start in range(0, len(frag), block):  # each block against itself and later uids only, the upper triangle
        shared = (by_key[start : start + block] @ by_key[start:].T).tocoo()  # no column is shared across clusters
        ia, ib, n_shared = shared.row + start, shared.col + start, shared.data
        keep = (ib > ia) & (frag[ia] != frag[ib])
        ia, ib, n_shared = ia[keep], ib[keep], n_shared[keep]
        if len(ia) == 0:
            continue
        # cheap bounds on the position union, exact count only where they disagree
        n_a, n_b = n_pos[ia], n_pos[ib]
        certified = n_shared / (n_a + n_b - n_shared) >= ej_floor
        undecided = np.flatnonzero(~certified & (n_shared / np.maximum(n_a, n_b) >= ej_floor))
        if len(undecided) > 0:
            same_pos = shared_positions(by_pos, ia[undecided], ib[undecided], n_pos_max)
            certified[undecided] = n_shared[undecided] / (n_a[undecided] + n_b[undecided] - same_pos) >= ej_floor
        ia, ib = ia[certified], ib[certified]
        n_certified += np.bincount(clus[ia], minlength=len(batch))
        pair_keys.update(np.unique(clus_frag[ia] * n_frag + frag[ib]).tolist())
    for key in pair_keys:
        i_clus, fa = divmod(key // n_frag, n_frag)
        frag_pairs[i_clus].add((fa, key % n_frag))
    return list(zip(n_certified.tolist(), frag_pairs))


def certified_fragment_pairs(clusters, ej_floor):
    """(number of certifying uid pairs, set of (fragment, fragment) pairs they join) for each
    (frag_of_uid, uid_muts) of <clusters>. A cross-fragment uid pair certifies when its shared
    base-specific mutations over the union of its mutated positions (enhanced jaccard) reach <ej_floor>."""
    out = [(0, set()) for _ in clusters]
    todo = []  # (index in clusters, uids, frag_of_uid, uid_muts) where there is a pair to test
    for i_clus, (frag_of_uid, uid_muts) in enumerate(clusters):
        uids = [u for u in uid_muts if u in frag_of_uid]
        if len(uids) >= 2:
            todo.append((i_clus, uids, frag_of_uid, uid_muts))
    max_uids = int(CROSS_PAIRS_BLOCK_ENTRIES ** 0.5)  # small clusters are batched up to here, so one block holds their product
    start = 0
    while start < len(todo):
        stop, n_uids = start + 1, len(todo[start][1])
        while stop < len(todo) and n_uids + len(todo[stop][1]) <= max_uids:
            n_uids += len(todo[stop][1])
            stop += 1
        for (i_clus, _, _, _), certified in zip(todo[start:stop], _certified_in_batch([t[1:] for t in todo[start:stop]], ej_floor)):
            out[i_clus] = certified
        start = stop
    return out


# ----------------------------------------------------------------------------
# Convergence-aware veto for the heavy split. Members sharing an inferred
# rearrangement is evidence of common descent only when that rearrangement's total
# insertion length is rare enough that generating it repeatedly by independent
# convergent recombination is implausible, so the veto reads both.
# ----------------------------------------------------------------------------

# members that must share the modal rearrangement for the veto to apply
LENGTH_VETO_MIN_SHARED = 4
LENGTH_SAMPLE_DRAWS = 1000000  # rearrangements drawn to estimate the veto's cutoff
LENGTH_SAMPLE_SEED = 1  # fixed, so one parameter dir always gives one cutoff

# (name, column) for the two gene marginals and the two length tables the cutoff is
# sampled from; d/j gene draws condition len_vd/len_dj so the sampled median reflects
# the parameter dir's real length distribution rather than an unconditioned one
_LENGTH_TABLE_COLUMNS = [('d', 'd_gene'), ('j', 'j_gene'),
                         ('len_vd', 'vd_insertion'), ('len_dj', 'dj_insertion')]


def _length_table_specs():
    """(name, file, [varying column, conditioning columns...]) per table."""
    from partis import utils
    specs = []
    for name, column in _LENGTH_TABLE_COLUMNS:
        cols = [column] + utils.column_dependencies[column]
        specs.append((name, utils.get_parameter_fname(column_and_deps=cols), cols))
    return specs


LENGTH_TABLE_SPECS = _length_table_specs()


def read_length_tables(parameter_dir):
    """Read the d/j gene marginals and the len_vd/len_dj tables from <parameter_dir>/hmm (the
    locus-level parameter dir) and normalise each within its conditioning variable. Returns
    {name: {(value, conditioned-on...): probability}}, or None if <parameter_dir> is None.
    Raises if a dir was passed but a table is missing or unreadable."""
    if parameter_dir is None:
        return None
    tdir = '%s/hmm' % parameter_dir
    if not os.path.isdir(tdir):  # also accept the hmm dir itself
        tdir = parameter_dir
    tables = {}
    for name, fname, cols in LENGTH_TABLE_SPECS:
        counts = defaultdict(dict)
        try:
            with open('%s/%s' % (tdir, fname)) as tfile:
                for row in csv.DictReader(tfile):
                    counts[tuple(row[c] for c in cols[1:])][row[cols[0]]] = float(row['count'])
        except (IOError, OSError, KeyError, ValueError) as terr:
            raise Exception('couldn\'t read length table %s/%s (%s)' % (tdir, fname, terr))
        tables[name] = {}
        for cond, cfo in counts.items():
            tot = sum(cfo.values())
            for val, count in cfo.items():
                tables[name][(val,) + cond] = count / tot if tot > 0 else 0.
    return tables


def get_rearrangement(feat):
    """The full rearrangement (v, d, j, four deletions, two insertion lengths) from one uid's
    rearrangement features, or None if any of them is missing."""
    if feat is None or feat.get('vdj') is None:
        return None
    vals = [feat.get(k) for k in ('v_3p_del', 'd_5p_del', 'd_3p_del', 'j_5p_del', 'len_vd', 'len_dj')]
    if any(v is None for v in vals):
        return None
    return tuple(feat['vdj']) + tuple(vals)


def get_cluster_rearrangement(uids, uid_rearr_features):
    """Modal full rearrangement over a cluster's members and how many carry it, or (None, 0)."""
    counts = defaultdict(int)
    for uid in uids:
        rearr = get_rearrangement(uid_rearr_features.get(uid) if uid_rearr_features is not None else None)
        if rearr is not None:
            counts[rearr] += 1
    if len(counts) == 0:
        return None, 0
    modal = max(sorted(counts), key=counts.get)  # sorted so ties don't depend on dict order
    return modal, counts[modal]


def _sampling_choices(table):
    """{conditioned-on: (values, probabilities)} for weighted sampling from a normalised table."""
    by_cond = defaultdict(list)
    for key, prob in table.items():
        by_cond[key[1:]].append((key[0], prob))
    choices = {}
    for cond, vfo in by_cond.items():
        probs = np.array([p for _, p in vfo])
        if probs.sum() <= 0:  # nothing to draw, and normalising would divide by zero
            continue
        choices[cond] = ([v for v, _ in vfo], probs / probs.sum())  # p= wants an exact sum
    return choices


def _index_groups(picks):
    """{drawn value: index array} over a sampled column, i.e. which draws condition on what."""
    order = np.argsort(picks, kind='stable')
    spicks = picks[order]
    edges = np.flatnonzero(np.concatenate(([True], spicks[1:] != spicks[:-1], [True])))
    return dict((spicks[edges[i]], order[edges[i] : edges[i + 1]]) for i in range(len(edges) - 1))


def _draw_conditioned(rng, choices, groups, genes, n_draws):
    """One draw per index in <groups> ({gene index: draw indices}), from the length
    distribution conditioned on that gene. A gene the table never saw draws length zero."""
    vals = np.zeros(n_draws)
    for igene, idxs in groups.items():
        cond = (genes[igene],)
        if cond not in choices:
            continue
        cvals, cprobs = choices[cond]
        picks = rng.choice(len(cvals), size=len(idxs), p=cprobs)
        vals[idxs] = np.asarray(cvals, dtype=float)[picks]
    return vals


def sample_length_median(tables, n_draws=LENGTH_SAMPLE_DRAWS, seed=LENGTH_SAMPLE_SEED):
    """Median total insertion length (len_vd + len_dj) of rearrangements drawn from <tables>,
    i.e. of the rearrangement distribution the parameter dir itself defines, so it does not
    depend on how the input was clustered. d and j gene are drawn first so len_vd/len_dj come
    from their real gene-conditioned distributions rather than an unconditioned one.
    Deterministic given <seed>."""
    rng = np.random.RandomState(seed)
    choices = dict((name, _sampling_choices(tables[name])) for name, _, _ in LENGTH_TABLE_SPECS)
    genes, groups = {}, {}
    for reg in ('d', 'j'):
        genes[reg], cprobs = choices[reg][()]
        picks = rng.choice(len(genes[reg]), size=n_draws, p=cprobs)
        groups[reg] = _index_groups(picks)
    lens_total = np.zeros(n_draws)
    for name, reg in [('len_vd', 'd'), ('len_dj', 'j')]:
        lens_total += _draw_conditioned(rng, choices[name], groups[reg], genes[reg], n_draws)
    return float(np.median(lens_total))


_length_veto_cache = {}  # parameter dir -> (tables, cutoff), since every group resolves the same dir


def length_veto_inputs(parameter_dir):
    """(tables, length cutoff) for the heavy split's veto, derived from <parameter_dir> alone.
    Both None, with a warning, when no dir was passed; an unreadable dir raises rather than
    warns. Cached, so a locus samples its cutoff once."""
    if parameter_dir in _length_veto_cache:
        return _length_veto_cache[parameter_dir]
    from partis import utils
    tables = read_length_tables(parameter_dir)
    if tables is None:
        print('  %s no parameter dir passed, so the heavy split\'s length veto is off'
              % utils.wrnstr(), flush=True)
        cutoff = None
    else:
        cutoff = sample_length_median(tables)
        print('  length veto: cutoff (model median over %d draws) len_vd + len_dj >= %.1f' % (LENGTH_SAMPLE_DRAWS, cutoff), flush=True)
    _length_veto_cache[parameter_dir] = (tables, cutoff)
    return tables, cutoff


def validate_length_tables(parameter_dir):
    """Read the length veto's tables and discard them, to check the parameter dir is complete."""
    read_length_tables(parameter_dir)


def compatible_naive_keys(naive_counts):
    """{naive: key} for the distinct sw naives of one cluster (<naive_counts>: naive -> members).

    Two naives agree when they match at every column where both have a base (N is no base), so
    reads covering different parts of the V are not grouped apart by coverage alone. Naives are
    taken most covered first: each joins a group whose naives it all agrees with, on at least one
    column compared (most columns compared, then most members, then earliest group), and takes the
    key of that group's first naive, else it starts a group under itself. If lengths differ, every
    naive is its own key.
    """
    naives = sorted(naive_counts, key=lambda s: (-(len(s) - s.count(N_BASE)), -naive_counts[s], s))
    keys = dict((s, s) for s in naives)
    if len(naives) < 2 or len(set(len(s) for s in naives)) > 1:
        return keys
    enc = encode_naives(naives)
    valid = enc != N_BYTE
    if (valid == valid[0]).all():  # one N pattern: agreeing naives are the same string
        return keys
    first_naive_idx, group_sizes = [], []  # per group: index of its first naive, members so far
    group_enc = np.full_like(enc, N_BYTE)  # per group: the bases of its naives
    for i, s in enumerate(naives):
        n_groups = len(first_naive_idx)
        both = (group_enc[:n_groups] != N_BYTE) & valid[i]
        n_both = both.sum(axis=1)
        agrees = (n_both > 0) & ~((group_enc[:n_groups] != enc[i]) & both).any(axis=1)
        fits = np.flatnonzero(agrees).tolist()
        if len(fits) == 0:
            group_enc[n_groups] = enc[i]
            first_naive_idx.append(i)
            group_sizes.append(naive_counts[s])
            continue
        g = max(fits, key=lambda k: (n_both[k], group_sizes[k], -k))
        added = valid[i] & (group_enc[g] == N_BYTE)  # columns this naive is the first of its group to cover
        group_enc[g, added] = enc[i, added]
        group_sizes[g] += naive_counts[s]
        keys[s] = naives[first_naive_idx[g]]
    return keys


def split_on_naive_identity(partition, uid_sw_naives, uid_muts_sw, min_cluster_size=2,
                            ej_floor=EJ_SAME_FAMILY_FLOOR, uid_rearr_features=None,
                            length_cutoff=None,
                            length_veto_min_shared=LENGTH_VETO_MIN_SHARED):
    """Heavy split: sw naive agreement (N is no base) proposes the split, shared mutations veto it.

    Members are grouped by agreeing sw naives (compatible_naive_keys). One-member groups are
    absorbed into the nearest corroborated one, then fragments are re-merged when a
    cross-fragment pair's enhanced jaccard reaches ej_floor. uid_muts_sw is mutations against
    each sequence's own sw naive.

    length_veto_min_shared: keep a cluster whole, unsplit, when this many members share its modal
    rearrangement and that rearrangement's total insertion length (len_vd + len_dj) is at or
    above <length_cutoff>, i.e. long enough that reproducing it by independent convergent
    recombination is implausible. Keyed on the rearrangement rather than on the naive, so
    convergently-similar naives do not trip it. Disabled, with a log line, when no
    <length_cutoff> was derived, i.e. no parameter dir was passed.
    """
    per_cluster = []  # per input cluster, the clusters it becomes
    proposals = []  # (index in per_cluster, frags, frag_of_uid, muts_sw)
    ctr = defaultdict(int)
    length_veto_on = (length_cutoff is not None
                      and length_veto_min_shared is not None and length_veto_min_shared > 0)

    def length_vetoed(uids):
        if not length_veto_on:
            return False
        rearr, n_shared = get_cluster_rearrangement(uids, uid_rearr_features)
        if rearr is None or n_shared < length_veto_min_shared:
            return False
        return rearr[7] + rearr[8] >= length_cutoff  # len_vd + len_dj

    for cluster in partition:
        if len(cluster) < min_cluster_size:
            per_cluster.append([list(cluster)])
            ctr['below_min_size'] += 1
            continue

        if length_vetoed(cluster):
            per_cluster.append([list(cluster)])
            ctr['length_veto'] += 1
            continue

        uid_list = list(cluster)
        cluster_naives = dict((u, uid_sw_naives[u]) for u in uid_list if u in uid_sw_naives)
        naive_keys = compatible_naive_keys(Counter(cluster_naives.values()))
        uid_keys = dict((u, naive_keys[nv]) for u, nv in cluster_naives.items())

        if len(set(uid_keys.values())) <= 1:  # nothing to propose
            per_cluster.append([list(cluster)])
            ctr['single_naive'] += 1
            continue
        if len(uid_keys) < len(uid_list):  # a member with no naive cannot be grouped, so fail closed
            per_cluster.append([list(cluster)])
            ctr['missing_naive'] += 1
            continue

        groups = defaultdict(list)
        for uid in uid_list:
            groups[uid_keys[uid]].append(uid)
        proposed, n_snapped = snap_unsupported(list(groups.items()))
        ctr['snapped'] += n_snapped
        if len(proposed) <= 1:
            per_cluster.append([list(cluster)])
            ctr['no_proposal'] += 1
            continue

        frags = [mem for _, mem in proposed]
        frag_of_uid = dict((u, i) for i, f in enumerate(frags) for u in f)
        muts_sw = dict((u, uid_muts_sw[u]) for u in uid_list if u in uid_muts_sw)
        proposals.append((len(per_cluster), frags, frag_of_uid, muts_sw))
        per_cluster.append([list(cluster)])  # kept unless the split is accepted below

    # every proposal certified in one call, so small clusters share sparse products
    certified = certified_fragment_pairs([(frag_of_uid, muts_sw) for _, _, frag_of_uid, muts_sw in proposals], ej_floor)
    for (i_cluster, frags, _, _), (n_certified, frag_pairs) in zip(proposals, certified):
        ffind, funion = _union_find(len(frags))
        for fa, fb in frag_pairs:
            funion(fa, fb)
        ctr['certified_pairs'] += n_certified

        validated = defaultdict(list)
        for i in range(len(frags)):
            validated[ffind(i)].extend(frags[i])
        groups_out = list(validated.values())
        if len(groups_out) > 1:
            ctr['accepted'] += 1
            per_cluster[i_cluster] = groups_out
        else:
            ctr['rejected'] += 1
    out_partition = [c for clusters in per_cluster for c in clusters]

    # held counts clusters the veto touched, not ones whose outcome it changed
    length_label = ', %d held (length veto)' % ctr['length_veto'] if ctr['length_veto'] > 0 else ''
    print('  naive-identity split: %d accepted, %d rejected (veto), %d skipped (single naive), %d skipped (no proposal), %d rejected (missing naive), %d skipped (below min cluster size)%s' % (
        ctr['accepted'], ctr['rejected'], ctr['single_naive'], ctr['no_proposal'], ctr['missing_naive'], ctr['below_min_size'], length_label), flush=True)
    print('  %d members snapped, %d pairs certified, %d -> %d clusters' % (
        ctr['snapped'], ctr['certified_pairs'], len(partition), len(out_partition)), flush=True)
    return out_partition


MERGE_FDR_TARGET = 0.05  # max estimated fdr, against the null, for the per-group p-value cutoff
MERGE_CONSENSUS_ALPHA = 0.05  # per-entry binomial tail a consensus entry must clear against its own frequency
MERGE_MIN_MEMBERS = 2  # members the smaller fragment of an accepted pair needs
MERGE_NULL_PAIRS_PER_CANDIDATE = 10  # null pairs drawn per candidate pair, for cdf resolution
MERGE_NULL_PAIRS_MIN = 20000  # null sample size floor
MERGE_NULL_MIN_SAMPLE = 100  # fewer null pairs than this: no cutoff, so the group abstains from merging
MERGE_NULL_SEED = 1
MERGE_NULL_TRIES_PER_PAIR = 50  # draws per wanted null pair before a small group stops trying
MERGE_COUNT_KEYS = ('skipped_singleton', 'naive_candidates', 'rejected_junction', 'vdj_override', 'rejected_insufficient', 'skipped_difflen')  # merge proposal tallies
MergeTally = namedtuple('MergeTally', 'n_accepted n_rejected_pvalue n_rejected_min_members')


def junction_calls_overlap(a, b, ja, jb, uid_rearr_features):
    """True if each fragment's modal junction call is among the other fragment's member calls."""
    calls = [{(uid_rearr_features[u].get('v_3p_del'), uid_rearr_features[u].get('j_5p_del')) for u in f if u in uid_rearr_features}
             for f in (a, b)]
    return ja in calls[1] and jb in calls[0]


class _MergeEvidence(object):
    """Shared-descent p-values between the fragments of one refine group. Each fragment's consensus
    keeps the entries its members carry more often than chance, and each entry's frequency is raised
    to the share of the group's fragments carrying it, so a systematic germline miscall that many
    unrelated fragments carry is no evidence."""

    def __init__(self, frags, fps, uid_to_muts_with_base, get_mut_freq, n_seqs, look_up=None):
        """get_mut_freq(uid, pos, base): (frequency, n_obs or None) of one of uid's mutations.
        look_up(uid), if set, is called on each lone mutated member, which can have no mutation to ask for."""
        self.frags, self.fps = frags, fps
        self.muts, self.get_mut_freq, self.look_up, self.n_seqs = uid_to_muts_with_base, get_mut_freq, look_up, n_seqs
        self.pcache = _PerUidPvalCache(n_seqs, WEIGHT_GRID_NATS)
        self.pair_p = {}
        self.adj_freqs = {}
        self.mut_sets = {}
        self.cons = [self._consensus(i) for i in range(len(frags))]
        counts, n = defaultdict(int), 0
        for (muts, _, _), (_, n_w) in zip(self.cons, fps):
            if n_w > 0 and muts:
                n += 1
                for k in muts.items():
                    counts[k] += 1
        self.group_rate = {k: c / n for k, c in counts.items()}

    def _consensus(self, i):
        # (muts, freqs, n_obs): the one mutated member's own, or the entries more members carry than chance
        frag, (fp, n_w) = self.frags[i], self.fps[i]
        muts, freqs, obs = {}, {}, {}

        def keep(pos, base, f, n_obs):
            muts[pos] = base
            freqs[(pos, base)] = f
            if n_obs is not None:
                obs[(pos, base)] = n_obs

        if n_w == 1:
            uid = next(u for u in frag if self.muts.get(u) is not None)
            if self.look_up is not None:
                self.look_up(uid)
            for pos, base in self.muts[uid].items():
                keep(pos, base, *self.get_mut_freq(uid, pos, base))
        elif n_w > 1:
            carriers = first_carriers(frag, self.muts)
            for pos, bases in fp.items():
                base = max(bases, key=bases.get)
                if bases[base] < FINGERPRINT_MIN_COUNT_FLOOR:
                    continue
                f, n_obs = self.get_mut_freq(carriers[(pos, base)], pos, base)
                if bdtrc(bases[base] - 1, n_w, f) >= MERGE_CONSENSUS_ALPHA:  # P(X >= count), X ~ Binomial(n_w, f)
                    continue
                keep(pos, base, f, n_obs)
        return muts, freqs, obs

    def _adjusted_freqs(self, i):
        # fragment i's consensus freqs raised to the group rate, built once per fragment
        if i not in self.adj_freqs:
            muts, freqs, _ = self.cons[i]
            self.adj_freqs[i] = {k: max(freqs.get(k, NO_GERMLINE_FREQ), self.group_rate.get(k, 0.0)) for k in muts.items()}
        return self.adj_freqs[i]

    def _mut_set(self, i):
        if i not in self.mut_sets:
            self.mut_sets[i] = frozenset(self.cons[i][0].items())
        return self.mut_sets[i]

    def pvalue(self, i, j, cache_pair=True):
        """cache_pair=False computes without caching the pair, for null pairs no one asks for again."""
        i, j = min(i, j), max(i, j)  # one cache entry per pair, whichever order the null draws it in
        p = self.pair_p.get((i, j))
        if p is None:
            (ma, _, oa), (mb, _, ob) = self.cons[i], self.cons[j]
            p = weighted_shared_descent_pvalue(
                ma, mb, self._adjusted_freqs(i), self._adjusted_freqs(j), self.n_seqs, oa, ob,
                cache=self.pcache, uid_a=i, uid_b=j, shared=self._mut_set(i) & self._mut_set(j)) if ma and mb else 1.0
            if cache_pair:
                self.pair_p[(i, j)] = p
        return p

    def sample_null(self, n_target, naives, vdjs, naive_threshold):
        """p-values of distinct fragment pairs with the same v gene and naive length but naives
        farther apart than <naive_threshold>, so pairs the proposer never offers."""
        buckets = defaultdict(list)
        for i, (vdj, naive) in enumerate(zip(vdjs, naives)):
            if self.fps[i][1] > 0 and vdj is not None and naive is not None:
                buckets[(vdj[0], len(naive))].append(i)
        keys = [k for k, v in buckets.items() if len(v) >= 2]
        if not keys:
            return []
        cum_weights = list(itertools.accumulate(len(buckets[k]) * (len(buckets[k]) - 1) for k in keys))  # built once, as choices(weights=) would
        enc = encode_naives(naives)
        rng = random.Random(MERGE_NULL_SEED)
        max_tries = MERGE_NULL_TRIES_PER_PAIR * n_target
        out, n_tries, seen, n_frags = [], 0, set(), len(self.frags)
        while len(out) < n_target and n_tries < max_tries:
            # batched so the naive distances are one array op
            pairs = []
            for _ in range(min(MERGE_NULL_DRAW_CHUNK, max_tries - n_tries)):
                n_tries += 1
                a, b = rng.sample(buckets[rng.choices(keys, cum_weights=cum_weights)[0]], 2)
                if len(self.frags[a]) == 1 and len(self.frags[b]) == 1:  # the proposer never offers singleton pairs
                    continue
                pairs.append((a, b))
            if not pairs:
                continue
            ia, ib = np.array(pairs).T
            for a, b, far in zip(ia.tolist(), ib.tolist(), (hamming_frac_rows(enc, ia, ib) > naive_threshold).tolist()):  # buckets already match naive length
                key = min(a, b) * n_frags + max(a, b)
                if not far or key in seen:  # distinct null pairs only, so a small group cannot fill the null with one pair
                    continue
                seen.add(key)
                out.append(self.pvalue(a, b, cache_pair=False))
                if len(out) == n_target:
                    break
        return out


def merge_fdr_cutoff(cand_ps, null_ps):
    """(cutoff, rule): the loosest candidate p at which the candidates at or below it hold
    MERGE_FDR_TARGET against the null cdf, floored at 1 / (n_null + 1). None abstains.
    Uses the empirical null cdf, unlike _fdr_cutoff, which extrapolates a fitted null tail."""
    if len(null_ps) < MERGE_NULL_MIN_SAMPLE:
        return None, 'null sample too small'
    cand, nps = sorted(cand_ps), sorted(null_ps)
    alpha = None
    for k, p in enumerate(cand, start=1):
        if k < len(cand) and cand[k] == p:  # take ties together
            continue
        if len(cand) * ((bisect.bisect_right(nps, p) + 1) / (len(nps) + 1)) / k <= MERGE_FDR_TARGET:
            alpha = p
    return alpha, 'fdr' if alpha is not None else 'no candidate p meets the fdr target'


def onehot_naives(arr, n_byte):
    """(n, len) uint8 naives -> (one-hot over the non-N symbols present, non-N mask), both float32.

    One-hot inner product counts matching non-N positions, mask inner product counts compared
    positions, so N-aware hamming is a matrix product. Counts are integral in float32.
    """
    symbols = [s for s in np.unique(arr) if s != n_byte]
    n_seqs, seq_len = arr.shape
    oh = np.zeros((n_seqs, seq_len * len(symbols)), dtype=np.float32)
    for si, sym in enumerate(symbols):
        oh[:, si * seq_len:(si + 1) * seq_len] = (arr == sym)
    return oh, (arr != n_byte).astype(np.float32)


def naive_pairs_below(oh, mask, idx_a, idx_b, threshold, symmetric, chunk_size=2000):
    """Yield index pairs whose N-aware naive hamming frac is at or below <threshold>, blocked to
    bound memory. symmetric means idx_a and idx_b are the same set, so only one triangle is walked
    and each pair comes out once; otherwise the two sets must be disjoint."""
    max_mism = int(threshold * mask.shape[1]) + 1  # no pair at or below the threshold has more mismatches
    for ca in range(0, len(idx_a), chunk_size):
        ra = idx_a[ca:ca + chunk_size]
        oh_a, mask_a = oh[ra], mask[ra]
        cb_start = ca if symmetric else 0
        for cb in range(cb_start, len(idx_b), chunk_size):
            rb = idx_b[cb:cb + chunk_size]
            if symmetric and cb == ca:
                compared, matches = mask_a @ mask_a.T, oh_a @ oh_a.T
            else:
                compared, matches = mask_a @ mask[rb].T, oh_a @ oh[rb].T
            pa, pb = np.nonzero(compared - matches <= max_mism)
            n_cmp = compared[pa, pb].astype(np.int32)
            mism = n_cmp - matches[pa, pb].astype(np.int32)
            below = np.where(n_cmp > 0, mism / np.maximum(n_cmp, 1), 1.0) <= threshold
            for ia, ib in zip(pa[below].tolist(), pb[below].tolist()):
                ia, ib = ra[ia], rb[ib]
                if symmetric and ia >= ib:
                    continue
                yield (ia, ib) if ia < ib else (ib, ia)


def _bucket_merge_candidates(frags, uid_sw_naives, uid_to_muts_with_base, uid_rearr_features, naive_threshold,
                             skip_singleton_merge, counts):
    """Fragment pairs of one cdr3 bucket with naives within <naive_threshold> that pass the junction
    guard and both carry mutations, as local index pairs. <counts> tallies the pairs dropped at each
    step. Returns (frag_naives, frag_vdjs, frag_fps, pairs)."""
    frag_naives = [get_fragment_naive(f, uid_sw_naives) for f in frags]
    frag_juncs = [get_fragment_junction(f, uid_rearr_features) for f in frags]
    frag_vdjs = [get_fragment_vdj(f, uid_rearr_features) for f in frags]
    frag_fps = [get_cluster_fingerprint(f, uid_to_muts_with_base) for f in frags]
    frag_sizes = [len(f) for f in frags]
    cands, examined = [], set()

    # group fragments by naive to reduce comparisons
    naive_to_frags = defaultdict(list)
    for i, naive in enumerate(frag_naives):
        if naive is not None:
            naive_to_frags[naive].append(i)

    def junction_verdict(i, j):
        # '' to pass, 'block' to reject on a junction mismatch, 'rescue' when a shared vdj with
        # overlapping calls on both sides overrides that mismatch
        ji, jj = frag_juncs[i], frag_juncs[j]
        if ji is None or jj is None or ji == jj:
            return ''
        if (frag_vdjs[i] is not None and frag_vdjs[i] == frag_vdjs[j] and min(frag_sizes[i], frag_sizes[j]) >= MERGE_MIN_MEMBERS
                and junction_calls_overlap(frags[i], frags[j], ji, jj, uid_rearr_features)):
            return 'rescue'
        return 'block'

    def examine(i, j):
        # one naive-similar fragment pair through the junction guard, kept as a candidate if both sides carry mutations
        if (i, j) in examined:
            return
        examined.add((i, j))
        # skip singleton-singleton merges: both survived vsearch+HA
        # as singletons, likely true singletons not fragments
        if skip_singleton_merge and frag_sizes[i] == 1 and frag_sizes[j] == 1:
            counts['skipped_singleton'] += 1
            return
        counts['naive_candidates'] += 1
        verdict = junction_verdict(i, j)
        if verdict == 'block':
            counts['rejected_junction'] += 1
            return
        if verdict == 'rescue':
            counts['vdj_override'] += 1
        if frag_fps[i][1] == 0 or frag_fps[j][1] == 0:
            counts['rejected_insufficient'] += 1
            return
        cands.append((i, j))

    # within same-naive bucket: always naive-similar
    for naive_seq, indices in naive_to_frags.items():
        for ii in range(len(indices)):
            for jj in range(ii + 1, len(indices)):
                examine(indices[ii], indices[jj])

    # cross-bucket: vectorized pairwise hamming to find near-match naives
    unique_naives = list(naive_to_frags.keys())
    if len(unique_naives) >= 2:
        seq_len = len(unique_naives[0])
        same_len = [n for n in unique_naives if len(n) == seq_len]
        diff_len = [n for n in unique_naives if len(n) != seq_len]

        if len(same_len) >= 2:
            arr = encode_naives(same_len)
            oh, mask = onehot_naives(arr, N_BYTE)

            def examine_naive_pair(ni_idx, nj_idx):
                for i in naive_to_frags[same_len[ni_idx]]:
                    for j in naive_to_frags[same_len[nj_idx]]:
                        examine(min(i, j), max(i, j))

            naive_keys, wildcard, key_groups, vdj_groups = _junction_groups(same_len, naive_to_frags, frag_juncs, frag_vdjs, frag_sizes)

            for group in key_groups.values():
                if len(group) >= 2:
                    for ni_idx, nj_idx in naive_pairs_below(oh, mask, group, group, naive_threshold, True):
                        examine_naive_pair(ni_idx, nj_idx)
            # a keyless naive passes the guard against anything, so it needs all of same_len
            if len(wildcard) > 0:
                keyed = [idx for idx in range(len(same_len)) if naive_keys[idx] is not None]
                for ni_idx, nj_idx in naive_pairs_below(oh, mask, wildcard, wildcard, naive_threshold, True):
                    examine_naive_pair(ni_idx, nj_idx)
                if len(keyed) > 0:
                    for ni_idx, nj_idx in naive_pairs_below(oh, mask, wildcard, keyed, naive_threshold, False):
                        examine_naive_pair(ni_idx, nj_idx)
            # rescue-eligible pairs, minus the same-key ones already done above
            for group in vdj_groups.values():
                if len(group) >= 2:
                    for ni_idx, nj_idx in naive_pairs_below(oh, mask, group, group, naive_threshold, True):
                        if len(naive_keys[ni_idx] & naive_keys[nj_idx]) > 0:
                            continue
                        examine_naive_pair(ni_idx, nj_idx)

        # handle different-length naives with Python fallback (rare)
        for n1 in diff_len:
            for n2_seq in unique_naives:
                if n2_seq <= n1:
                    continue
                if len(n2_seq) != len(n1):  # never compared, so never merged: count so it is not silent
                    counts['skipped_difflen'] += 1
                    continue
                if hamming_frac(n1, n2_seq) > naive_threshold:
                    continue
                for i in naive_to_frags[n1]:
                    for j in naive_to_frags[n2_seq]:
                        examine(min(i, j), max(i, j))
    return frag_naives, frag_vdjs, frag_fps, cands


def _junction_groups(same_len, naive_to_frags, frag_juncs, frag_vdjs, frag_sizes):
    """Group the naives in <same_len> by index so only pairs that could survive the junction guard
    get a distance: same junction key, either side missing a key (wildcard), or a shared vdj triple
    where the rescue is live. Returns (keys per naive, None if any fragment lacks one; wildcard
    indices; indices by key; indices by vdj)."""
    naive_keys, wildcard = [], []
    key_groups, vdj_groups = defaultdict(list), defaultdict(list)
    for idx, naive_seq in enumerate(same_len):
        keys, vdjs = set(), set()
        for i in naive_to_frags[naive_seq]:
            if frag_juncs[i] is None:
                keys = None
                break
            keys.add(frag_juncs[i])
            if frag_vdjs[i] is not None and frag_sizes[i] >= MERGE_MIN_MEMBERS:
                vdjs.add(frag_vdjs[i])
        naive_keys.append(keys)
        if keys is None:
            wildcard.append(idx)
        else:
            for key in keys:
                key_groups[key].append(idx)
            for vdj in vdjs:
                vdj_groups[vdj].append(idx)
    return naive_keys, wildcard, key_groups, vdj_groups


def _accept_merge_pairs(buckets, evidence, cutoff):
    """Union each bucket's pairs at or below <cutoff> whose smaller fragment has MERGE_MIN_MEMBERS.
    A bucket with offset None has no pairs and passes through. Returns (merged partition, MergeTally)."""
    merged_partition = []
    n_accepted, n_rejected_pvalue, n_rejected_min_members = 0, 0, 0
    for frags, offset, pairs in buckets:
        if offset is None:
            merged_partition.extend(frags)
            continue
        find, union = _union_find(len(frags))
        for i, j in pairs:
            if cutoff is None or evidence.pvalue(offset + i, offset + j) > cutoff:
                n_rejected_pvalue += 1
            elif min(len(frags[i]), len(frags[j])) < MERGE_MIN_MEMBERS:
                n_rejected_min_members += 1
            else:
                union(i, j)
                n_accepted += 1
        components = defaultdict(list)
        for i in range(len(frags)):
            components[find(i)].extend(frags[i])
        merged_partition.extend(components.values())
    return merged_partition, MergeTally(n_accepted, n_rejected_pvalue, n_rejected_min_members)


def merge_on_naive_similarity(split_partition, uid_info, uid_sw_naives,
                              uid_to_muts_with_base, naive_threshold,
                              skip_singleton_merge=False, uid_rearr_features=None,
                              mute_freq_dir=None, uid_part_antns=None, glfo=None):
    """Heavy merge: propose fragment pairs with similar naives, then merge those whose shared
    mutations are too improbable for unrelated fragments.

    Pairs are proposed within each cdr3 length when their naives are within <naive_threshold>.
    The junction guard drops a pair whose modal (v_3p_del, j_5p_del) calls disagree, unless both
    fragments have MERGE_MIN_MEMBERS, share a v/d/j triple, and each modal call is among the other
    fragment's member calls. Each remaining pair gets a shared-descent p-value between the two
    fragments' consensus mutations. The cutoff is the loosest p at which accepted pairs hold
    MERGE_FDR_TARGET against a null of same-v, same-length fragment pairs whose naives are too far
    apart to be proposed. The group rate, null and cutoff are per refine group, pooled over its cdr3
    buckets with at least two fragments; a refine group whose null is too small, or where no p
    meets the target, merges nothing. Accepted pairs also need MERGE_MIN_MEMBERS in the smaller
    fragment; the cutoff counts every candidate pair, including those, which makes it stricter than
    a cutoff over multi-member pairs only.

    Naive distances are computed only within groups that could survive the junction guard, and as a
    matrix product rather than elementwise.

    If skip_singleton_merge=True, skip pairs where BOTH clusters are singletons. True singletons
    (survived vsearch + HA) should stay singletons.

    mute_freq_dir, uid_part_antns, glfo: population-level per-position mutation frequency
    table, plus the annotations needed to look each uid up in it.
    """
    missing = [n for n, v in (('mute_freq_dir', mute_freq_dir), ('uid_part_antns', uid_part_antns), ('glfo', glfo),
                              ('uid_rearr_features', uid_rearr_features)) if v is None]
    if missing:
        raise Exception('merge_on_naive_similarity missing %s' % ', '.join(missing))

    cdr3_frags = defaultdict(list)
    for cluster in split_partition:
        cdr3_len = None
        for uid in cluster:
            if uid in uid_info:
                cdr3_len = uid_info[uid]['cdr3_length']
                break
        cdr3_frags[cdr3_len].append(cluster)

    counts = dict.fromkeys(MERGE_COUNT_KEYS, 0)

    uid_frames = {}
    param_dir_counts = {}

    def get_frame(uid):
        if uid not in uid_frames:
            uid_frames[uid] = uid_param_dir_frame(uid, uid_part_antns, glfo, counts=param_dir_counts)
        return uid_frames[uid]

    def get_mut_freq(uid, pos, base):
        # parameter dir frequency of <base> at <pos> in <uid>, with no lookup of its other mutations
        antn, bounds = get_frame(uid)
        return param_dir_entry_freq(pos, base, antn, bounds, glfo, mute_freq_dir)

    # fragments of every cdr3 bucket pooled, since the group rate, null and cutoff are per refine group
    pool_frags, pool_fps, pool_naives, pool_vdjs = [], [], [], []
    buckets = []  # (frags, pool offset or None, candidate pairs as local indices) per cdr3 bucket
    for cdr3_len, frags in cdr3_frags.items():
        if len(frags) < 2:
            buckets.append((frags, None, None))
            continue
        frag_naives, frag_vdjs, frag_fps, cands = _bucket_merge_candidates(
            frags, uid_sw_naives, uid_to_muts_with_base, uid_rearr_features, naive_threshold, skip_singleton_merge, counts)
        buckets.append((frags, len(pool_frags), cands))
        pool_frags.extend(frags)
        pool_fps.extend(frag_fps)
        pool_naives.extend(frag_naives)
        pool_vdjs.extend(frag_vdjs)

    evidence = _MergeEvidence(pool_frags, pool_fps, uid_to_muts_with_base, get_mut_freq, sum(len(c) for c in split_partition), look_up=get_frame)
    cand_ps = [evidence.pvalue(offset + i, offset + j) for _, offset, pairs in buckets if offset is not None for i, j in pairs]
    n_null = max(MERGE_NULL_PAIRS_MIN, MERGE_NULL_PAIRS_PER_CANDIDATE * len(cand_ps))
    null_ps = evidence.sample_null(n_null, pool_naives, pool_vdjs, naive_threshold)
    cutoff, rule = merge_fdr_cutoff(cand_ps, null_ps)

    merged_partition, tally = _accept_merge_pairs(buckets, evidence, cutoff)

    n_merges = len(split_partition) - len(merged_partition)
    skip_label = ', %d skipped (singleton-singleton)' % counts['skipped_singleton'] if counts['skipped_singleton'] > 0 else ''
    skip_label += ', %d skipped (naive length mismatch)' % counts['skipped_difflen'] if counts['skipped_difflen'] > 0 else ''
    junc_label = ', %d rejected (junction)' % counts['rejected_junction'] if counts['rejected_junction'] > 0 else ''
    junc_label += ', %d rescued (vdj)' % counts['vdj_override'] if counts['vdj_override'] > 0 else ''
    print('  naive-similarity merge: %d naive candidates, %d rejected (insufficient signal)%s%s' % (
        counts['naive_candidates'], counts['rejected_insufficient'], junc_label, skip_label))
    print('  p-value cutoff %s (%s, %d candidate pairs, %d null pairs): %d accepted, %d %s, %d rejected (min members)' % (
        '%.3g' % cutoff if cutoff is not None else 'none', rule, len(cand_ps), len(null_ps), tally.n_accepted, tally.n_rejected_pvalue,
        'rejected (p-value)' if cutoff is not None else 'abstained (no cutoff)', tally.n_rejected_min_members))
    print('  %d merges, %d -> %d clusters' % (n_merges, len(split_partition), len(merged_partition)))
    n_gene_missing = param_dir_counts.get('gene_missing_from_glfo', 0)
    n_no_antn = param_dir_counts.get('no_antn', 0)
    if n_gene_missing > 0 or n_no_antn > 0:
        from partis import utils
        print('  %s per-gene mute-freqs: %d uid-lookups had a v/d/j gene call missing from glfo '
              '(no region bounds, every position fell back to NO_GERMLINE_FREQ, not the smoothing floor, '
              'since there was no per-gene mute-freqs signal), %d uids had no partition-frame annotation' % (
                  utils.wrnstr(), n_gene_missing, n_no_antn), flush=True)
    return merged_partition


# ----------------------------------------------------------------------------
# Light link test: weighted shared descent. Each shared mutation is weighted by
# -log of its frequency in the refine input, and the null is conditioned on one
# member's mutation set, so it stays defined for a cluster of any size.
# ----------------------------------------------------------------------------

WEIGHT_GRID_NATS = 0.25  # bin width for the exact tail dp
FREQ_SMOOTH_COUNT = 0.5  # count floor for an unobserved (position, base)
_TINY = 1e-300

# derive_bin_alpha's fdr targets and null-tail fit constants
WEIGHTED_DESCENT_FDR_PRIMARY = 0.05
WEIGHTED_DESCENT_FDR_RETRY = 0.25
WEIGHTED_DESCENT_FIT_FLOOR = 1e-3  # p above this is signal-free bulk, fitted then extrapolated inwards
WEIGHTED_DESCENT_MIN_TAIL_N = 10  # degenerate-fit floor, not a trust threshold
WEIGHTED_DESCENT_SE_Z = 1.0  # rate_hat - z*SE, SE = rate_hat/sqrt(n)
WEIGHTED_DESCENT_RATE_FLOOR = 1e-6
WEIGHTED_DESCENT_CAND = [10 ** (-e / 2.0) for e in range(40, 1, -1)]  # log-spaced candidates, tightest first
# loosest cutoff derive_bin_alpha can return: a candidate at or over the fit floor has no null count
WEIGHTED_DESCENT_MAX_CUTOFF = max(c for c in WEIGHTED_DESCENT_CAND if -math.log10(c) > -math.log10(WEIGHTED_DESCENT_FIT_FLOOR))
# low edges of the mutation bins of derive_mut_bin_cutoffs
WEIGHTED_DESCENT_MUT_BIN_LOWS = [1, 2, 3, 5, 7, 10, 14, 20, 28, 40, 56, 80, 113, 160]
WEIGHTED_DESCENT_MUT_BIN_FDR = 0.05
WEIGHTED_DESCENT_MUT_BIN_MAX_CUTOFF = 1e-3  # loosest cutoff of a mutation bin; the scan keeps p under it
_MUT_BIN_LOWS_SQUARED = np.array(WEIGHTED_DESCENT_MUT_BIN_LOWS, dtype=np.int64) ** 2


def _fit_null_tail_se(sample, z=WEIGHTED_DESCENT_SE_Z, min_n=WEIGHTED_DESCENT_MIN_TAIL_N):
    """Exponential fit to u = -log10(p) over the signal-free bulk, rate pulled down by z*SE.
    Returns (rate, u0, frac), or None below <min_n> tail points or on a degenerate fit."""
    u0 = -math.log10(WEIGHTED_DESCENT_FIT_FLOOR)
    tail = [-math.log10(p) for p in sample if 0 < p < WEIGHTED_DESCENT_FIT_FLOOR]
    n = len(tail)
    if n < min_n:
        return None
    frac = n / float(len(sample))
    mean_excess = sum(u - u0 for u in tail) / n
    if mean_excess <= 0:
        return None
    rate_hat = 1.0 / mean_excess
    se = rate_hat / math.sqrt(n)
    rate = max(rate_hat - z * se, WEIGHTED_DESCENT_RATE_FLOOR)
    return rate, u0, frac


def _expected_null_below(cut, fit, n_total):
    rate, u0, frac = fit
    u = -math.log10(cut)
    if u <= u0:
        return None  # inside the fitted region, so the fit says nothing useful
    return n_total * frac * math.exp(-rate * (u - u0))


def _fdr_cutoff(target, fit, counts, n_total):
    """Loosest candidate in WEIGHTED_DESCENT_CAND whose extrapolated null share stays under <target>."""
    best = None
    for cut, cnt in zip(WEIGHTED_DESCENT_CAND, counts):
        exp_null = _expected_null_below(cut, fit, n_total)
        if exp_null is None or cnt == 0:
            continue
        if min(1.0, exp_null / float(cnt)) <= target:  # keep scanning: loosest passing cutoff wins
            best = cut
    return best


def derive_bin_alpha(sample, counts, n_total):
    """Fit the null tail, then WEIGHTED_DESCENT_FDR_PRIMARY with one retry at WEIGHTED_DESCENT_FDR_RETRY. Returns
    (alpha, diag), alpha None if the fit fails or neither target is reachable."""
    fit = _fit_null_tail_se(sample)
    if fit is None:
        return None, {'fit_rate': None, 'fit_frac': None, 'rule': None}
    diag = {'fit_rate': fit[0], 'fit_frac': fit[2]}
    for target in (WEIGHTED_DESCENT_FDR_PRIMARY, WEIGHTED_DESCENT_FDR_RETRY):
        cutoff = _fdr_cutoff(target, fit, counts, n_total)
        if cutoff is not None:
            return cutoff, dict(diag, rule='fdr:%.3g' % target)
    return None, dict(diag, rule=None)


def _pair_mut_bins(n_muts_a, n_muts_b):
    """Mutation bin of each pair, by the geometric mean of its two mutation counts."""
    return np.searchsorted(_MUT_BIN_LOWS_SQUARED, n_muts_a * n_muts_b, side='right') - 1


def _all_pair_mut_bin_counts(n_muts):
    """Count of every pair of one cluster per mutation bin. <n_muts>: the mutation count of each of its scanned seqs."""
    vals, n = np.unique(n_muts, return_counts=True)
    i, j = np.triu_indices(len(vals))
    counts = np.zeros(len(WEIGHTED_DESCENT_MUT_BIN_LOWS), dtype=np.int64)
    np.add.at(counts, _pair_mut_bins(vals[i], vals[j]), np.where(i == j, n[i] * (n[i] - 1) // 2, n[i] * n[j]))
    return counts


def derive_mut_bin_cutoffs(bin_alpha, mut_bin_hist, mean_n_muts):
    """Link cutoff per mutation bin. A bin whose upper edge is under <mean_n_muts> takes the loosest candidate,
    at most WEIGHTED_DESCENT_MUT_BIN_MAX_CUTOFF, at which its pairs expected by chance are at most
    WEIGHTED_DESCENT_MUT_BIN_FDR of its pairs under the candidate.
    A bin with no such candidate, and every other bin, takes <bin_alpha>.
    A tuned cutoff, not a bound on chance links: the rule stops at the mean since the p-values of pairs
    mutated more than the mean are too small for the count of pairs expected by chance to hold.
    mut_bin_hist, mean_n_muts: as _scan_bin_full_pairs returns them."""
    cand = np.sort(WEIGHTED_DESCENT_CAND)
    hist = np.array(mut_bin_hist, dtype=np.int64)
    n_pairs, n_under = hist.sum(axis=1), np.cumsum(hist, axis=1)[:, :-1]  # pairs with p under each candidate
    cutoffs = np.full(len(hist), bin_alpha, dtype=np.float64)
    for ibin, upper in enumerate(WEIGHTED_DESCENT_MUT_BIN_LOWS[1:]):  # the last bin has no upper edge
        if upper >= mean_n_muts:
            break
        passes = (cand <= WEIGHTED_DESCENT_MUT_BIN_MAX_CUTOFF) & (n_under[ibin] > 0) & (n_pairs[ibin] * cand <= WEIGHTED_DESCENT_MUT_BIN_FDR * n_under[ibin])
        if passes.any():
            cutoffs[ibin] = cand[passes].max()
    return cutoffs


_PAIR_BLOCK_HEADER = '<I'  # n_pairs in this cluster's block
_PAIR_BLOCK_HEADER_SIZE = struct.calcsize(_PAIR_BLOCK_HEADER)
_PAIR_RECORD = '<iif'  # (i, o): positions in that cluster's own member list; p: float32
_PAIR_RECORD_SIZE = struct.calcsize(_PAIR_RECORD)


_PAIR_RECORDS = np.dtype([('i', '<i4'), ('o', '<i4'), ('p', '<f4')])  # _PAIR_RECORD, for arrays


def _begin_pair_block(spill_f):
    """Start one cluster's block (count header, then that many (i, o, p) records) in the bin's
    spill file, count 0, and return where the count sits. Always starts a block, even for no
    records, to stay in lockstep with clusters_uid_muts for the sequential re-read."""
    count_at = spill_f.tell()
    spill_f.write(struct.pack(_PAIR_BLOCK_HEADER, 0))
    return count_at


def _end_pair_block(spill_f, count_at, n_pairs):
    """Set the count of the block started at <count_at>, once its records are written."""
    if n_pairs > 0:
        spill_f.seek(count_at)
        spill_f.write(struct.pack(_PAIR_BLOCK_HEADER, n_pairs))
        spill_f.seek(0, os.SEEK_END)


def _read_pair_links(spill_f, mut_bin_cutoffs, n_muts, chunk=SHARED_DESCENT_SCAN_BLOCK_CELLS):
    """Read back one written block of a cluster, <n_muts> the mutation count of each member. Returns (linked, bounds):
    linked[bounds[i]:bounds[i + 1]] are the member-list positions in a record with position i and p under the
    cutoff of the pair's mutation bin."""
    n_pairs, = struct.unpack(_PAIR_BLOCK_HEADER, spill_f.read(_PAIR_BLOCK_HEADER_SIZE))
    ends = [np.zeros(0, dtype=np.int64)] * 2
    for n_left in range(n_pairs, 0, -chunk):
        records = np.frombuffer(spill_f.read(_PAIR_RECORD_SIZE * min(chunk, n_left)), dtype=_PAIR_RECORDS)
        cutoffs = mut_bin_cutoffs[_pair_mut_bins(n_muts[records['i']], n_muts[records['o']])]
        records = records[records['p'].astype(np.float64) < cutoffs]  # as the float the record unpacks to
        ends = [np.concatenate([e, records[key]]) for e, key in zip(ends, 'io')]
    src, dst = np.concatenate(ends), np.concatenate(ends[::-1])
    by_src = np.argsort(src, kind='stable')
    return dst[by_src], np.searchsorted(src[by_src], np.arange(len(n_muts) + 1))


def _shared_descent_matrices(wbs):
    """(weights, carriers), csr over (uid, mutation) for the weight bins <wbs> of one cluster:
    each uid's surprisal bins above 0, and a 1 at each of its mutations. (weights @ carriers.T)[a, b]
    is the observed score of a over the mutations it shares with b."""
    cols = {}
    w_cols, w_bins, w_ptr, c_cols, c_ptr = [], [], [0], [], [0]
    for wb in wbs:
        for key, (_, nbin) in wb.items():
            col = cols.setdefault(key, len(cols))
            c_cols.append(col)
            if nbin > 0:
                w_cols.append(col)
                w_bins.append(nbin)
        w_ptr.append(len(w_cols))
        c_ptr.append(len(c_cols))
    shape = (len(wbs), len(cols))
    weights = sparse.csr_matrix((np.array(w_bins, dtype=np.int64), np.array(w_cols, dtype=np.int64), w_ptr), shape=shape)
    carriers = sparse.csr_matrix((np.ones(len(c_cols), dtype=np.int64), np.array(c_cols, dtype=np.int64), c_ptr), shape=shape)
    return weights, carriers


def _uid_pvalue_logs(wbs, weights, carriers, block_cells):
    """log of each uid's conditional p-value against every other uid of its cluster, as one
    _PerUidPvalCache gives them when the pairs are scored in scan order.
    Returns (table, start, dp_uid, dp_other, dp_log). table[start[a] + t] is the curve value of a
    at score t, with start[a] 0 and table[0] 0.0 for an a that never reads its curve.
    (dp_uid, dp_other, dp_log) are the values from the dp, sorted by uid."""
    n = len(wbs)
    totals = np.asarray(weights.sum(axis=1)).ravel()
    carriers_t = carriers.T.tocsr()
    tables, start, n_table = [np.zeros(1)], np.zeros(n, dtype=np.int64), 1
    dp_uid, dp_other, dp_log = [], [], []
    n_rows = max(1, block_cells // n)
    for r0 in range(0, n, n_rows):
        r1 = min(r0 + n_rows, n)
        scores = (weights[r0:r1] @ carriers_t).toarray()  # [a - r0, b]: score of a with b, b in scan order
        scores[np.arange(r1 - r0), np.arange(r0, r1)] = 0
        # the dp scores a pair until the scores before it sum to more than the total
        passed = np.cumsum(scores, axis=1) > totals[r0:r1, None]
        last_dp = np.where(passed.any(axis=1), passed.argmax(axis=1), n)
        scored = scores > 0
        rows, others = np.nonzero(scored & (np.arange(n)[None, :] <= last_dp[:, None]))
        dp_uid.append(rows + r0)
        dp_other.append(others)
        t_obs, ends = scores[rows, others].tolist(), np.cumsum(np.bincount(rows, minlength=r1 - r0)).tolist()
        for a, first, last, n_scored in zip(range(r0, r1), [0] + ends, ends, scored.sum(axis=1).tolist()):
            tails, survival = _tail_dps(wbs[a], t_obs[first:last], with_curve=last - first < n_scored)
            dp_log.extend(math.log(max(p, _TINY)) for p in tails)
            if survival is not None:
                logs = np.fromiter(map(math.log, np.clip(np.array(survival), _TINY, 1.0).tolist()), dtype=np.float64, count=len(survival))
                logs[0] = 0.0  # a score of 0 is p = 1
                start[a] = n_table
                tables.append(logs)
                n_table += len(logs)
    return np.concatenate(tables), start, np.concatenate(dp_uid), np.concatenate(dp_other), np.array(dp_log, dtype=np.float64)


def _cluster_pair_pvalues(wbs, block_cells):
    """weighted_shared_descent_pvalue() through one _PerUidPvalCache for every pair of one
    cluster. <wbs>: the weight bins of its uids, in scan order. Yields (a, b, p) arrays, positions
    in <wbs> with a < b, for the pairs with p < 1.0, in scan order, about <block_cells> pairs at a time."""
    n = len(wbs)
    if n < 2:
        return
    weights, carriers = _shared_descent_matrices(wbs)
    table, start, dp_uid, dp_other, dp_log = _uid_pvalue_logs(wbs, weights, carriers, block_cells)
    has_curve = start > 0
    by_other = np.argsort(dp_other, kind='stable')
    dp_other_sorted = dp_other[by_other]
    r0 = 0
    while r0 < n - 1:
        r1 = min(r0 + max(1, block_cells // (n - r0)), n)
        # [a - r0, b - r0]: score of a with b, and of b with a
        own = (weights[r0:r1] @ carriers[r0:].T).toarray()
        other = (weights[r0:] @ carriers[r0:r1].T).toarray().T
        log_a = table[np.where(has_curve[r0:r1, None], start[r0:r1, None] + own, 0)]
        log_b = table[np.where(has_curve[None, r0:], start[None, r0:] + other, 0)]
        first, last = np.searchsorted(dp_uid, [r0, r1])
        keep = dp_other[first:last] >= r0
        log_a[dp_uid[first:last][keep] - r0, dp_other[first:last][keep] - r0] = dp_log[first:last][keep]
        first, last = np.searchsorted(dp_other_sorted, [r0, r1])
        rows = by_other[first:last]
        rows = rows[dp_uid[rows] >= r0]
        log_b[dp_other[rows] - r0, dp_uid[rows] - r0] = dp_log[rows]
        a, b = np.nonzero(np.triu((own > 0) | (other > 0), k=1))
        p = np.fromiter(map(math.exp, (0.5 * (log_a[a, b] + log_b[a, b])).tolist()), dtype=np.float64, count=len(a))
        below_one = p < 1.0
        yield a[below_one] + r0, b[below_one] + r0, p[below_one]
        r0 = r1


def _scan_bin_full_pairs(clusters_uid_muts, uid_part_antns, glfo, mute_freq_dir, n_seqs, spill_f,
                          counts=None, sample_cap=2000000, seed=1, block_cells=SHARED_DESCENT_SCAN_BLOCK_CELLS,
                          max_cutoff=WEIGHTED_DESCENT_MUT_BIN_MAX_CUTOFF):
    """Full within-cluster pairwise scan across every cluster in one bin. Every pair whose p,
    as the spill stores it, is under <max_cutoff> is appended to <spill_f> one cluster-block
    at a time, never held past its own cluster. Returns (sample, cand_counts, n_total,
    mut_bin_hist, mean_n_muts). Over the p < 1.0 pairs: n_total is their count; sample is a
    reservoir sample of p for the null-tail fit; cand_counts is the exact (unsampled) count of p
    below each WEIGHTED_DESCENT_CAND candidate. mut_bin_hist[ibin][k] is the count of pairs of a
    mutation bin with k candidates at or under p, over every pair of two scanned seqs of one cluster:
    the last column also holds the pairs with no p < 1.0. mean_n_muts is the mean mutation count of the scanned seqs
    (mutated, in a cluster of 2 or more). Raises on a repeated uid."""
    uids = [u for cluster, _ in clusters_uid_muts for u in cluster]
    if len(set(uids)) != len(uids):  # a uid is scored within one cluster only
        raise Exception('%d uids are in the shared-descent split input more than once' % (len(uids) - len(set(uids))))
    rng = np.random.default_rng(seed)
    sample, n_seen, n_total = np.empty(sample_cap), 0, 0
    cand = np.array(WEIGHTED_DESCENT_CAND)
    cand_order = np.argsort(cand)
    mut_bin_hist = np.zeros((len(WEIGHTED_DESCENT_MUT_BIN_LOWS), len(cand) + 1), dtype=np.int64)
    n_all_pairs = np.zeros(len(mut_bin_hist), dtype=np.int64)
    n_scanned_seqs = n_scanned_muts = 0
    for cluster, uid_muts in clusters_uid_muts:
        members = list(cluster)
        n = len(members)
        count_at = _begin_pair_block(spill_f)
        if n < 2:
            continue
        order = sorted(range(n), key=lambda i: -len(uid_muts.get(members[i], {}) or {}))
        freqs = {u: uid_param_dir_freqs(u, uid_muts.get(u, {}), uid_part_antns, glfo, mute_freq_dir, counts=counts) for u in members}
        scanned = [i for i in order if uid_muts.get(members[i])]  # no mutations is no pair
        wbs = [_weight_bins(uid_muts[members[i]], freqs[members[i]][0], n_seqs, WEIGHT_GRID_NATS, n_obs=freqs[members[i]][1])
               for i in scanned]
        n_muts = np.array([len(uid_muts[members[i]]) for i in scanned], dtype=np.int64)
        n_scanned_seqs += len(scanned)
        n_scanned_muts += int(n_muts.sum())
        n_all_pairs += _all_pair_mut_bin_counts(n_muts)
        scanned = np.array(scanned, dtype=np.int64)
        n_here = n_spilled = 0
        for a, b, ps in _cluster_pair_pvalues(wbs, block_cells):
            can_link = ps.astype(np.float32).astype(np.float64) < max_cutoff  # the test of _read_pair_links
            records = np.empty(np.count_nonzero(can_link), dtype=_PAIR_RECORDS)
            records['i'], records['o'], records['p'] = scanned[a[can_link]], scanned[b[can_link]], ps[can_link]
            spill_f.write(records.tobytes())
            n_spilled += len(records)
            n_here += len(ps)
            n_cand_under = np.searchsorted(cand[cand_order], ps, side='right')  # candidates at or under each p
            in_hist = _pair_mut_bins(n_muts[a], n_muts[b]) * mut_bin_hist.shape[1] + n_cand_under
            mut_bin_hist += np.bincount(in_hist, minlength=mut_bin_hist.size).reshape(mut_bin_hist.shape)
            n_fill = min(max(sample_cap - n_seen, 0), len(ps))
            sample[n_seen : n_seen + n_fill] = ps[:n_fill]
            n_seen += n_fill
            n_before = np.arange(n_seen, n_seen + len(ps) - n_fill)  # the p seen before each p past the cap
            slots = rng.integers(0, n_before, endpoint=True)  # past the cap, each p replaces a random earlier one
            in_sample = slots < sample_cap
            slots, i_last = np.unique(slots[in_sample][::-1], return_index=True)  # the last p drawn for a slot stays
            sample[slots] = ps[n_fill:][in_sample][::-1][i_last]
            n_seen += len(ps) - n_fill
        n_total += n_here
        _end_pair_block(spill_f, count_at, n_spilled)
    cand_counts = np.empty(len(cand), dtype=np.int64)
    cand_counts[cand_order] = np.cumsum(mut_bin_hist.sum(axis=0))[:len(cand)]
    mut_bin_hist[:, -1] += n_all_pairs - mut_bin_hist.sum(axis=1)  # the pairs with no p < 1.0, added after cand_counts is taken
    mean_n_muts = n_scanned_muts / float(n_scanned_seqs) if n_scanned_seqs > 0 else 0.0
    return sample[:min(n_seen, sample_cap)].tolist(), cand_counts.tolist(), n_total, mut_bin_hist.tolist(), mean_n_muts


def _weight_bins(muts, freqs, n_seqs, grid, n_obs):
    """{(pos, base): (frequency, surprisal in whole grid bins)} for one sequence's mutations.
    Each weight is binned rather than the sums, which is not a bound in either direction: the
    dp returns the exact tail of the rounded statistic, which can sit above or below the tail
    of the unrounded one.

    n_obs: per-(pos, base) observation count from the per-gene mute-freqs table, sets that
    key's floor. A no-signal position is absent from n_obs, but its freq is already
    NO_GERMLINE_FREQ there, well above any floor n_seqs could produce as the .get() default."""
    out = {}
    for pos, base in muts.items():
        p = freqs.get((pos, base), 0.0)
        pfloor = FREQ_SMOOTH_COUNT / max(n_obs.get((pos, base), n_seqs), 1)
        if p < pfloor:
            p = pfloor
        elif p > 1.0:
            p = 1.0
        nbin = int(round(-math.log(p) / grid))
        out[(pos, base)] = (p, max(nbin, 0))
    return out


def _t_obs(wb, shared):
    """observed score: summed bins of the <shared> entries in <wb>"""
    return sum(wb[pb][1] for pb in shared if pb in wb)


TAIL_DP_LIST_MAX_BINS = 32  # a dp of at most this many bins runs on lists, not arrays


def _tail_dp_on_lists(wb, t_obs):
    """_tail_dp() without arrays: the same products and sums in the same order."""
    dist = [0.0] * t_obs
    dist[0] = 1.0
    tail = 0.0
    for p, nbin in wb.values():
        if nbin == 0:
            continue
        for d in dist[max(t_obs - nbin, 0):]:
            tail += d * p
        q = 1.0 - p
        nxt = [d * q for d in dist]
        for k in range(t_obs - nbin):
            nxt[nbin + k] += dist[k] * p
        dist = nxt
    return min(max(tail, 0.0), 1.0)


def _tail_dp(wb, t_obs):
    """P(T >= t_obs) by the truncated dp over <wb>."""
    if t_obs <= 0:
        return 1.0
    if t_obs <= TAIL_DP_LIST_MAX_BINS:
        return _tail_dp_on_lists(wb, t_obs)
    dist = np.zeros(t_obs)
    dist[0] = 1.0
    tail = 0.0
    for p, nbin in wb.values():
        if nbin == 0:
            continue  # a mutation everyone carries is no evidence either way
        for mass in (dist[max(t_obs - nbin, 0):] * p).tolist():  # summed in bin order, as a scalar loop would
            tail += mass
        nxt = dist * (1.0 - p)
        if nbin < t_obs:
            nxt[nbin:] += dist[:t_obs - nbin] * p
        dist = nxt
    return min(max(tail, 0.0), 1.0)


def _tail_dps(wb, t_obs_list, with_curve=False):
    """(tails, survival), from one pass over <wb>. tails: [_tail_dp(wb, t_obs) for t_obs in
    t_obs_list], each t_obs above 0. survival: that of _build_survival_curve(wb) if
    <with_curve>, else None."""
    if len(t_obs_list) == 0:
        return [], (_build_survival_curve(wb)[0] if with_curve else None)
    probs, nbins = [np.array(x) for x in zip(*[(p, nbin) for p, nbin in wb.values() if nbin > 0])]
    t_max = max(t_obs_list)
    before = np.zeros((len(nbins), t_max))  # the distribution each mutation starts from, below t_max
    dist = np.ones(1) if with_curve else np.zeros(t_max)
    dist[0] = 1.0
    for i, (p, nbin) in enumerate(zip(probs.tolist(), nbins.tolist())):
        if with_curve:  # the dp of _build_survival_curve, whose bins below t_max are the truncated dp's
            n_below = min(len(dist), t_max)
            before[i, :n_below] = dist[:n_below]
            nxt = np.zeros(len(dist) + nbin)
            nxt[:len(dist)] = dist * (1.0 - p)
            nxt[nbin:] += dist * p
        else:
            before[i] = dist
            nxt = dist * (1.0 - p)
            if nbin < t_max:
                nxt[nbin:] += dist[:t_max - nbin] * p
        dist = nxt
    survival = np.cumsum(dist[::-1])[::-1].tolist() if with_curve else None
    masses = before * probs[:, None]
    bins = np.arange(t_max)
    tails = []
    for t_obs in t_obs_list:  # the mass each mutation moves to t_obs or above, summed in mutation then bin order
        tail = np.cumsum(masses[:, :t_obs][bins[None, :t_obs] >= (t_obs - nbins)[:, None]])
        tails.append(min(max(float(tail[-1]), 0.0), 1.0) if len(tail) > 0 else 0.0)
    return tails, survival


def _conditional_pvalue(muts_cond, shared, freqs, n_seqs, grid, n_obs):
    """P(T >= T_obs), where T sums the surprisals of whichever of <muts_cond> another sequence
    carries independently. Exact by dp over binned surprisal, with everything at or above the
    observed value collected into a tail bucket."""
    wb = _weight_bins(muts_cond, freqs, n_seqs, grid, n_obs=n_obs)
    return _tail_dp(wb, _t_obs(wb, shared))


def _build_survival_curve(wb):
    """Untruncated dp over <wb>, reduced to the survival function S(t) = P(T >= t)."""
    dist = np.ones(1)
    for p, nbin in wb.values():
        if nbin == 0:
            continue
        nxt = np.zeros(len(dist) + nbin)
        nxt[:len(dist)] = dist * (1.0 - p)
        nxt[nbin:] += dist * p
        dist = nxt
    survival = np.cumsum(dist[::-1])[::-1]  # cumsum adds in sequence, from the top bin down
    return survival.tolist(), len(dist) - 1


def _survival_lookup(survival, max_t, t_obs):
    if t_obs <= 0:
        return 1.0
    if t_obs > max_t:
        return 0.0
    return min(max(survival[t_obs], 0.0), 1.0)


class _PerUidPvalCache(object):
    """Per-uid weight-bins cache, switching a uid to a full survival curve once its own
    pair count passes break-even."""

    def __init__(self, n_seqs, grid):
        self.n_seqs = n_seqs
        self.grid = grid
        self.wb = {}
        self.curve = {}
        self.use_curve = {}
        self.trunc_cost = {}

    def _get_wb(self, uid, muts, freqs, n_obs):
        wb = self.wb.get(uid)
        if wb is None:
            wb = _weight_bins(muts, freqs, self.n_seqs, self.grid, n_obs=n_obs)
            self.wb[uid] = wb
        return wb

    def conditional_pvalue(self, uid, muts, freqs, n_obs, shared):
        wb = self._get_wb(uid, muts, freqs, n_obs)
        if not wb:
            return 1.0
        t_obs = _t_obs(wb, shared)
        if self.use_curve.get(uid):
            survival, max_t = self.curve[uid]
            return _survival_lookup(survival, max_t, t_obs)
        p = _tail_dp(wb, t_obs)
        cost = self.trunc_cost.get(uid, 0) + t_obs
        self.trunc_cost[uid] = cost
        max_t = sum(nbin for _, nbin in wb.values() if nbin > 0)
        if cost > max_t:
            self.curve[uid] = _build_survival_curve(wb)
            self.use_curve[uid] = True
        return p


# ----------------------------------------------------------------------------
# Germline mute-freq lookups from the parameter directory: each uid is scored against
# its own V/J gene's per-position table, not one locus-wide statistic.
# ----------------------------------------------------------------------------

_PARAM_MUTE_FREQ_CACHE = {}  # (mute_freq_dir, gene) -> {pos: {base: freq, _N_OBS_KEY: n}} or None
_N_OBS_KEY = 'n_obs'  # not a base, so no collision with the A/C/G/T keys beside it
NO_GERMLINE_FREQ = 0.25  # uniform over the four bases where there is no germline source


def load_param_mute_freq_csv(mute_freq_dir, gene):
    """Per-position mutation frequencies for one germline gene, from
    <mute_freq_dir>/<gene, '*' -> '_star_'>.csv.
    None if the file does not exist or carries no rows (e.g. a light-locus D
    placeholder, header-only). Each row also carries _N_OBS_KEY, the summed *_obs counts
    at that position."""
    key = (mute_freq_dir, gene)
    if key in _PARAM_MUTE_FREQ_CACHE:
        return _PARAM_MUTE_FREQ_CACHE[key]
    import csv
    fname = os.path.join(mute_freq_dir, gene.replace('*', '_star_') + '.csv')
    rows = None
    if os.path.exists(fname):
        rows = {}
        with open(fname) as ffile:
            for row in csv.DictReader(ffile):
                frow = {b: float(row[b]) for b in ('A', 'C', 'G', 'T')}
                frow[_N_OBS_KEY] = sum(float(row.get(b + '_obs') or 0) for b in ('A', 'C', 'G', 'T'))
                rows[int(row['position'])] = frow
        if not rows:
            rows = None
    _PARAM_MUTE_FREQ_CACHE[key] = rows
    return rows


def param_dir_region_bounds(antn, glfo):
    """[start, end) bounds for v/d/j in the partition-frame coordinate <antn> is already
    in, rebuilt from glfo germline lengths since v_gl_seq/d_gl_seq/j_gl_seq are
    add_implicit_info()-only and absent from these no-recompute annotations."""
    def gl_len(region, gene, del_5p, del_3p):
        uneroded = glfo['seqs'].get(region, {}).get(gene)
        if uneroded is None:
            return None
        length = len(uneroded) - del_5p - del_3p
        return length if length >= 0 else None
    try:
        len_v = gl_len('v', antn['v_gene'], antn['v_5p_del'], antn['v_3p_del'])
        len_d = gl_len('d', antn['d_gene'], antn['d_5p_del'], antn['d_3p_del'])
        len_j = gl_len('j', antn['j_gene'], antn['j_5p_del'], antn['j_3p_del'])
    except (KeyError, TypeError):
        return None
    if len_v is None or len_d is None or len_j is None:
        return None
    start_v = len(antn['fv_insertion'])
    end_v = start_v + len_v
    start_d = end_v + len(antn['vd_insertion'])
    end_d = start_d + len_d
    start_j = end_d + len(antn['dj_insertion'])
    end_j = start_j + len_j
    end_jf = end_j + len(antn['jf_insertion'])
    return {'start_v': start_v, 'end_v': end_v, 'start_d': start_d, 'end_d': end_d,
            'start_j': start_j, 'end_j': end_j, 'end_jf': end_jf}


def param_dir_classify_pos(pos, bounds):
    """Region label ('v'/'d'/'j'/'insertion'/'other') for one partition-frame position."""
    if bounds is None:
        return 'other'
    if pos < bounds['start_v']:
        return 'insertion'  # fv_insertion
    if pos < bounds['end_v']:
        return 'v'
    if pos < bounds['start_d']:
        return 'insertion'  # vd_insertion
    if pos < bounds['end_d']:
        return 'd'
    if pos < bounds['start_j']:
        return 'insertion'  # dj_insertion
    if pos < bounds['end_j']:
        return 'j'
    if pos < bounds['end_jf']:
        return 'insertion'  # jf_insertion
    return 'other'


_BOUNDS_NOT_GIVEN = object()  # param_dir_region_bounds can return None, so None cannot mean not given


def param_dir_mutation_freq_and_obs(pos, base, antn, glfo, mute_freq_dir, bounds=_BOUNDS_NOT_GIVEN):
    """(frequency, n_obs) for one (partition-frame position, base) in the frame of <antn>
    (a partition-frame annotation, matching the frame <pos> is already in). n_obs is the
    observation count behind that germline position. <bounds>: param_dir_region_bounds(antn,
    glfo), if the caller already has it.

    (None, None) where there is no germline source: D-region (light loci have no real D)
    and every insertion (fv/vd/dj/jf) have no germline base by definition."""
    if bounds is _BOUNDS_NOT_GIVEN:
        bounds = param_dir_region_bounds(antn, glfo)
    region = param_dir_classify_pos(pos, bounds)
    if region == 'v':
        offset = max(0, len(antn['fv_insertion']) - antn['v_5p_del'])
        gl_pos, gene = pos - offset, antn['v_gene']
    elif region == 'j':
        gl_pos, gene = pos - bounds['start_j'] + antn['j_5p_del'], antn['j_gene']
    elif region == 'd':
        gl_pos, gene = pos - bounds['start_d'] + antn['d_5p_del'], antn['d_gene']
    else:
        return None, None
    rows = load_param_mute_freq_csv(mute_freq_dir, gene)
    if rows is None or gl_pos not in rows:
        return None, None
    n_obs = rows[gl_pos].get(_N_OBS_KEY)
    return rows[gl_pos].get(base), (n_obs if n_obs else None)


def param_dir_mutation_freq(pos, base, antn, glfo, mute_freq_dir):
    """Germline mutation frequency for one (partition-frame position, base)."""
    return param_dir_mutation_freq_and_obs(pos, base, antn, glfo, mute_freq_dir)[0]


def uid_param_dir_frame(uid, uid_part_antns, glfo, counts=None):
    """(partition-frame annotation, its region bounds) of uid, each None where there is none.
    <counts> as in uid_param_dir_freqs."""
    antn = uid_part_antns.get(uid)
    if antn is None:
        if counts is not None:
            counts['no_antn'] = counts.get('no_antn', 0) + 1
        return None, None
    bounds = param_dir_region_bounds(antn, glfo)
    if counts is not None and bounds is None:
        counts['gene_missing_from_glfo'] = counts.get('gene_missing_from_glfo', 0) + 1
    return antn, bounds


def param_dir_entry_freq(pos, base, antn, bounds, glfo, mute_freq_dir):
    """(frequency, n_obs) of one mutation of the uid whose uid_param_dir_frame is (<antn>, <bounds>):
    NO_GERMLINE_FREQ and None wherever there is no germline source or no annotation."""
    if antn is None:
        return NO_GERMLINE_FREQ, None
    f, n_obs = param_dir_mutation_freq_and_obs(pos, base, antn, glfo, mute_freq_dir, bounds=bounds)
    return (f if f is not None else NO_GERMLINE_FREQ), n_obs


def uid_param_dir_freqs(uid, muts, uid_part_antns, glfo, mute_freq_dir, counts=None):
    """({(pos, base): freq}, {(pos, base): n_obs}) for one uid's own mutations, sourced
    from the parameter directory. NO_GERMLINE_FREQ wherever there is no germline source or
    no partition-frame annotation; those (pos, base) are absent from the n_obs map.

    counts, if passed, is incremented in place so the caller can report how often the
    fallback fires and why: 'no_antn' (uid has no partition-frame annotation) and
    'gene_missing_from_glfo' (the uid's v/d/j gene call is not in <glfo>, so
    param_dir_region_bounds can't be built and every one of the uid's positions falls
    back to NO_GERMLINE_FREQ, not the smoothing floor, since there is no per-gene
    mute-freqs signal at all)."""
    antn, bounds = uid_param_dir_frame(uid, uid_part_antns, glfo, counts=counts)
    out, obs = {}, {}
    for pos, base in muts.items():
        out[(pos, base)], n_obs = param_dir_entry_freq(pos, base, antn, bounds, glfo, mute_freq_dir)
        if n_obs is not None:
            obs[(pos, base)] = n_obs
    return out, obs


def weighted_shared_descent_pvalue(muts_a, muts_b, freqs_a, freqs_b, n_seqs, n_obs_a, n_obs_b,
                                    grid=WEIGHT_GRID_NATS, cache=None, uid_a=None, uid_b=None, shared=None):
    """Probability that two unrelated sequences would share mutations this improbable, with
    each sequence scored against its own per-gene mute-freqs table (freqs_a, freqs_b) rather
    than one shared locus-wide table, since the germline frequency of a position depends on which
    V/J gene that sequence used. Returns 1.0 when nothing is shared. Pass <cache>/<uid_a>/
    <uid_b> to route through a _PerUidPvalCache instead of recomputing from scratch. <shared>:
    the (pos, base) entries both carry, if the caller already has them."""
    if shared is None:
        shared = [(pos, base) for pos, base in muts_a.items() if muts_b.get(pos) == base]
    if not shared:
        return 1.0
    if cache is not None:
        pa = cache.conditional_pvalue(uid_a, muts_a, freqs_a, n_obs_a, shared)
        pb = cache.conditional_pvalue(uid_b, muts_b, freqs_b, n_obs_b, shared)
    else:
        pa = _conditional_pvalue(muts_a, shared, freqs_a, n_seqs, grid, n_obs=n_obs_a)
        pb = _conditional_pvalue(muts_b, shared, freqs_b, n_seqs, grid, n_obs=n_obs_b)
    return math.exp(0.5 * (math.log(max(pa, _TINY)) + math.log(max(pb, _TINY))))


def split_by_weighted_descent(cluster, uid_muts, uid_part_antns, glfo, mute_freq_dir, n_seqs,
                               alpha, counts=None, links=None):
    """Split one cluster by weighted shared descent, assigning members to non-transitive
    greedy centroids, scoring each pair against the two sequences' own per-gene mute-freqs
    frequencies rather than a single locus-wide table. Returns a list of sub-clusters
    (lists of uids). counts: optional dict, incremented in place per fallback reason when
    a uid's own mutation frequency can't be sourced from the parameter directory.

    links: optional (linked, bounds) from _read_pair_links, the pairs of this same <cluster>'s
    member-list positions to link. When given, no p-value is computed and <alpha> is not used."""
    members = list(cluster)
    n = len(members)
    if n <= 1:
        return [list(members)]
    order = sorted(range(n), key=lambda i: -len(uid_muts.get(members[i], {}) or {}))
    if links is None:
        cache = {u: uid_param_dir_freqs(u, uid_muts.get(u, {}), uid_part_antns, glfo, mute_freq_dir, counts=counts) for u in members}
        freq_cache = {u: fo[0] for u, fo in cache.items()}
        obs_cache = {u: fo[1] for u, fo in cache.items()}
        pval_cache = _PerUidPvalCache(n_seqs, WEIGHT_GRID_NATS)
    else:
        linked, bounds = links
        rank = np.empty(n, dtype=np.int64)
        rank[order] = np.arange(n)

    def pval(mi, mo, ui, uo):
        return weighted_shared_descent_pvalue(
            mi, mo, freq_cache[ui], freq_cache[uo], n_seqs,
            n_obs_a=obs_cache[ui], n_obs_b=obs_cache[uo],
            cache=pval_cache, uid_a=ui, uid_b=uo)

    assigned = [False] * n
    clusters = []
    for i in order:
        if assigned[i]:
            continue
        assigned[i] = True
        sub = [members[i]]
        mi = uid_muts.get(members[i])
        ui = members[i]
        if links is not None:  # the linked members not yet assigned, in <order>
            to_i = linked[bounds[i]:bounds[i + 1]]
            for o in to_i[np.argsort(rank[to_i], kind='stable')].tolist():
                if not assigned[o]:
                    sub.append(members[o])
                    assigned[o] = True
            clusters.append(sub)
            continue
        for o in order:
            if assigned[o]:
                continue
            mo = uid_muts.get(members[o])
            if not mi or not mo:  # no mutations is no evidence either way
                continue
            uo = members[o]
            if pval(mi, mo, ui, uo) < alpha:
                sub.append(members[o])
                assigned[o] = True
        clusters.append(sub)
    return clusters


def _partition_has_real_d(uid_rearr_features):
    """True if any uid carries a real (non-placeholder) D gene (heavy chain).
    Light loci (igk/igl) have no real D, so this is False for them, which is how
    refine_partition picks between the heavy locus and light loci operators when
    light_chain is not passed explicitly."""
    if not uid_rearr_features:
        return False
    for feat in uid_rearr_features.values():
        if not isinstance(feat, dict):
            continue
        d_gene = feat.get('vdj', ('', '', ''))[1]
        if d_gene and 'x-x' not in d_gene and 'Dx' not in d_gene:
            return True
    return False


def split_on_shared_descent(partition, uid_info, uid_sw_naives, uid_part_antns, glfo, mute_freq_dir,
                            n_seqs, alpha=None):
    """Light split: split over-merged clusters by weighted shared descent. Every
    cluster of size >= 2 is passed to the proposer. Light chain only.

    uid_part_antns, glfo, mute_freq_dir: source each uid's own V/J germline mute-freqs
    table. Positions the table cannot cover (insertions, D) fall back to
    NO_GERMLINE_FREQ, not a smoothing floor.

    alpha: link threshold. None (default): fit one per-bin threshold from the pair
    p-value null tail, no split at all for this bin if that fails; a pair then links
    by the threshold of its mutation bin (derive_mut_bin_cutoffs). Pass an explicit
    float to use one fixed threshold for every pair instead."""
    result = []
    n_resplit = n_skipped = n_input_seqs = 0
    param_dir_counts = {}

    clusters_uid_muts = []
    for cluster in partition:
        if len(cluster) < 2:
            result.append(cluster)
            n_skipped += 1
            continue
        # per-cell mutations vs the SW naive, for the proposer
        known = [uid for uid in cluster if uid in uid_sw_naives and uid in uid_info]
        uid_muts = dict(zip(known, mutations_with_base_rows([uid_info[u]['seq'] for u in known], [uid_sw_naives[u] for u in known])))
        n_input_seqs += len(cluster)
        clusters_uid_muts.append((cluster, uid_muts))

    bin_alpha, spill_path = alpha, None
    try:
        if alpha is None:
            scratch_dir = os.environ.get('SLURM_TMPDIR') or os.environ.get('TMPDIR') or '/tmp'
            spill_fd, spill_path = tempfile.mkstemp(prefix='refine-pairpvals-', dir=scratch_dir)
            with os.fdopen(spill_fd, 'wb') as spill_f:
                sample, cand_counts, n_scanned, mut_bin_hist, mean_n_muts = _scan_bin_full_pairs(
                    clusters_uid_muts, uid_part_antns, glfo, mute_freq_dir, n_seqs, spill_f,
                    counts=param_dir_counts)
            bin_alpha, fit_diag = derive_bin_alpha(sample, cand_counts, n_scanned)
            if bin_alpha is not None and bin_alpha > WEIGHTED_DESCENT_MUT_BIN_MAX_CUTOFF:
                raise Exception('shared-descent cutoff %g is over %g, the scan keeps only p under it' % (bin_alpha, WEIGHTED_DESCENT_MUT_BIN_MAX_CUTOFF))
            if fit_diag['fit_rate'] is None:
                print('  shared-descent null fit: FAILED (fewer than %d tail p-values in %d pairs scanned)' % (
                    WEIGHTED_DESCENT_MIN_TAIL_N, n_scanned), flush=True)
            else:
                print('  shared-descent null fit: rate=%.4g frac=%.4g (%d pairs scanned)' % (
                    fit_diag['fit_rate'], fit_diag['fit_frac'], n_scanned), flush=True)
            if bin_alpha is None:
                print('  shared-descent: no cutoff met fdr:%.3g or the fdr:%.3g retry -- NO ACTION, '
                      'all %d clusters in this bin left unchanged' % (
                          WEIGHTED_DESCENT_FDR_PRIMARY, WEIGHTED_DESCENT_FDR_RETRY, len(clusters_uid_muts)), flush=True)
            else:
                print('  shared-descent: cutoff %.4g derived via %s' % (bin_alpha, fit_diag['rule']), flush=True)
                mut_bin_cutoffs = derive_mut_bin_cutoffs(bin_alpha, mut_bin_hist, mean_n_muts)
                own = ['%d+ %.3g' % (low, cut) for low, cut in zip(WEIGHTED_DESCENT_MUT_BIN_LOWS, mut_bin_cutoffs) if cut != bin_alpha]
                print('  shared-descent: mean %.1f mutations per scanned seq, mutation bins with their own cutoff: %s' % (
                    mean_n_muts, ', '.join(own) if own else 'none'), flush=True)

        with (open(spill_path, 'rb') if bin_alpha is not None and spill_path is not None else contextlib.nullcontext()) as spill_r:
            for cluster, uid_muts in clusters_uid_muts:
                if bin_alpha is None:
                    result.append(cluster)  # no defensible cutoff for this bin: leave every cluster as-is
                    continue
                links = None
                if spill_r is not None:
                    n_muts = np.array([len(uid_muts.get(u) or {}) for u in cluster], dtype=np.int64)
                    links = _read_pair_links(spill_r, mut_bin_cutoffs, n_muts)
                pieces = split_by_weighted_descent(
                    list(cluster), uid_muts, uid_part_antns, glfo, mute_freq_dir, n_seqs, bin_alpha,
                    counts=param_dir_counts, links=links)
                result.extend(pieces)
                if len(pieces) > 1:
                    n_resplit += 1
    finally:
        if spill_path is not None:
            os.remove(spill_path)

    n_result_singletons = sum(1 for c in result if len(c) == 1)
    alpha_label = '%.3g' % bin_alpha if bin_alpha is not None else 'none (no split)'
    print('  shared-descent split [alpha=%s]: %d re-split (%d seqs processed), %d skipped, %d -> %d clusters (%d singletons)' % (
        alpha_label, n_resplit, n_input_seqs, n_skipped,
        len(partition), len(result), n_result_singletons), flush=True)
    n_gene_missing = param_dir_counts.get('gene_missing_from_glfo', 0)
    n_no_antn = param_dir_counts.get('no_antn', 0)
    if n_gene_missing > 0 or n_no_antn > 0:
        from partis import utils
        print('  %s per-gene mute-freqs: %d uid-lookups had a v/d/j gene call missing from glfo '
              '(no region bounds, every position fell back to NO_GERMLINE_FREQ, not the smoothing floor, '
              'since there was no per-gene mute-freqs signal), %d uids had no partition-frame annotation' % (
                  utils.wrnstr(), n_gene_missing, n_no_antn), flush=True)
    return result


def calc_metrics(true_partition, inf_partition):
    uid_to_fam = {}
    for i, fam in enumerate(true_partition):
        for u in fam:
            uid_to_fam[u] = i

    family_sizes = defaultdict(int)
    for fam_id in uid_to_fam.values():
        family_sizes[fam_id] += 1

    total_weight = 0
    purity_sum = 0
    for cluster in inf_partition:
        fams = defaultdict(int)
        for uid in cluster:
            if uid in uid_to_fam:
                fams[uid_to_fam[uid]] += 1
        if not fams:
            continue
        dominant = max(fams.values())
        size = sum(fams.values())
        purity_sum += size * (dominant / size)
        total_weight += size
    purity = purity_sum / total_weight if total_weight > 0 else 0

    fam_clusters = defaultdict(lambda: defaultdict(int))
    uid_to_clust = {}
    for i, cluster in enumerate(inf_partition):
        for uid in cluster:
            uid_to_clust[uid] = i

    for uid, fam_id in uid_to_fam.items():
        if uid in uid_to_clust:
            fam_clusters[fam_id][uid_to_clust[uid]] += 1

    comp_sum = 0
    comp_weight = 0
    for fam_id, clust_counts in fam_clusters.items():
        fam_size = family_sizes[fam_id]
        if fam_size < 2:
            continue
        dominant = max(clust_counts.values())
        comp_sum += fam_size * (dominant / fam_size)
        comp_weight += fam_size
    completeness = comp_sum / comp_weight if comp_weight > 0 else 0

    return purity, completeness


def refine_partition(partition, uid_info, uid_sw_naives, uid_rearr_features=None,
                     naive_threshold=None,
                     skip_singleton_merge=True,
                     min_cluster_size=2, light_chain=None, alpha=None,
                     parameter_dir=None, length_veto_min_shared=LENGTH_VETO_MIN_SHARED,
                     verbose=True,
                     mute_freq_dir=None, uid_part_antns=None, glfo=None):
    """Run refinement and return the refined partition.

    partition: list of clusters, each a list of uids.
    uid_info: uid -> {'seq', 'naive', 'cdr3_length'} (partition annotations).
    uid_sw_naives: uid -> per-sequence SW naive_seq.
    uid_rearr_features: uid -> {'vdj': (v, d, j), 'v_3p_del', 'j_5p_del', 'd_5p_del',
    'd_3p_del', 'len_vd', 'len_dj'}.

    Which operators run forks on chain, since each is built on the signal its locus
    provides: heavy splits on naive agreement then merges on naive similarity, light
    splits on shared descent and nothing else. light_chain: if None, inferred from
    D-gene presence in uid_rearr_features.
    alpha: light shared-descent link threshold. None (default): derive per-bin, see
    split_on_shared_descent.

    parameter_dir: the locus-level parameter dir, and the only input the heavy locus's
    length veto takes: its length cutoff is derived from it here, so any caller passing the
    same dir refines the same way. Absent, the veto warns and stays off; present but
    incomplete, it raises instead. It reaches only the heavy locus.

    mute_freq_dir, uid_part_antns, glfo: required for both chains. Population-level
    per-position mutation frequency table, plus the annotations needed to look each uid
    up in it.

    """
    partition = [list(c) for c in partition]
    all_uids = set(uid for c in partition for uid in c)
    # sw naives have to already be in the partition frame (read_refine_inputs does this), since a
    # frame mismatch shifts every position silently
    badfo = [(u, len(uid_info[u]['seq']), len(uid_sw_naives[u])) for u in all_uids
             if u in uid_info and u in uid_sw_naives and len(uid_info[u]['seq']) != len(uid_sw_naives[u])]
    if len(badfo) > 0:
        raise Exception('%d uids whose sw naive is not in the partition frame (e.g. %s); pass naives through pad_sw_naive()' % (len(badfo), badfo[:3]))
    n_no_naive = sum(1 for uid in all_uids if uid not in uid_sw_naives)
    if n_no_naive > 0:  # validation keys off naives, so a split fails closed and keeps these fragments intact
        print('  warning: %d/%d input seqs have no sw naive (refine validates on naives; their fragments are kept intact)' % (n_no_naive, len(all_uids)), flush=True)
    uids = list(uid_info)
    sw_uids = [uid for uid in uids if uid in uid_sw_naives]
    uid_to_muts_with_base = dict(zip(uids, mutations_with_base_rows([uid_info[u]['seq'] for u in uids], [uid_info[u]['naive'] for u in uids])))
    # mutations against each sequence's own sw naive
    uid_to_muts_sw = dict(zip(sw_uids, mutations_with_base_rows([uid_info[u]['seq'] for u in sw_uids], [uid_sw_naives[u] for u in sw_uids])))

    # resolved before any refinement, so the d-gene test gates all of it
    has_d = _partition_has_real_d(uid_rearr_features)
    if light_chain is None:
        if not uid_rearr_features:  # otherwise the light path is taken silently
            print('  warning: no rearrangement features, so assuming light chain', flush=True)
        light_chain = not has_d
    elif light_chain == has_d:  # cross check the caller's locus, since a stray d call means one of them is wrong
        from partis import utils
        print('  %s locus says %s chain but the d genes say %s: using the locus, but check the annotations'
              % (utils.wrnstr(), 'light' if light_chain else 'heavy', 'heavy' if has_d else 'light'), flush=True)

    if light_chain:
        missing = [n for n, v in (('mute_freq_dir', mute_freq_dir), ('uid_part_antns', uid_part_antns), ('glfo', glfo)) if v is None]
        if missing:
            raise Exception('light-chain refine missing %s' % ', '.join(missing))
        if verbose:
            alpha_label = '%.3g' % alpha if alpha is not None else 'auto'
            print('\n=== light: shared-descent split (alpha=%s) ===' % alpha_label, flush=True)
        tstart = time.time()
        out = split_on_shared_descent(partition, uid_info, uid_sw_naives, uid_part_antns, glfo,
                                      mute_freq_dir, len(uid_to_muts_sw), alpha=alpha)
        print('  timing: shared-descent split %.2f s' % (time.time() - tstart), flush=True)
        return out

    missing = [n for n, v in (('mute_freq_dir', mute_freq_dir), ('uid_part_antns', uid_part_antns), ('glfo', glfo)) if v is None]
    if missing:
        raise Exception('heavy-chain refine missing %s' % ', '.join(missing))

    naive_thresh = (naive_threshold if naive_threshold is not None
                    else estimate_naive_threshold(partition, uid_sw_naives))

    _, length_cutoff = (
        length_veto_inputs(parameter_dir) if length_veto_min_shared else (None, None))
    if verbose:
        length_str = ('' if length_cutoff is None
                      else ', length veto at %d shared and len_vd + len_dj >= %.1f' % (
                          length_veto_min_shared, length_cutoff))
        print('\n=== heavy: naive-identity split (EJ veto >= %.2f%s) ===' % (EJ_SAME_FAMILY_FLOOR, length_str), flush=True)
    tstart = time.time()
    split_partition = split_on_naive_identity(
        partition, uid_sw_naives, uid_to_muts_sw, min_cluster_size,
        uid_rearr_features=uid_rearr_features, length_cutoff=length_cutoff,
        length_veto_min_shared=length_veto_min_shared)
    tsplit = time.time()
    print('  timing: naive-identity split %.2f s' % (tsplit - tstart), flush=True)

    if verbose:
        print('\n=== heavy: naive-similarity merge (naive <= %.4f, fdr %.2f) ===' % (
            naive_thresh, MERGE_FDR_TARGET), flush=True)
    out = merge_on_naive_similarity(
        split_partition, uid_info, uid_sw_naives, uid_to_muts_with_base, naive_thresh,
        skip_singleton_merge=skip_singleton_merge, uid_rearr_features=uid_rearr_features,
        mute_freq_dir=mute_freq_dir, uid_part_antns=uid_part_antns, glfo=glfo)
    print('  timing: naive-similarity merge %.2f s' % (time.time() - tsplit), flush=True)
    return out


# ----------------------------------------------------------------------------
# File I/O layer (reads already-generated partition + sw-cache, writes full
# partis output). Kept separate from the pure algorithm above; imports
# partis.utils lazily so refine_partition() stays dependency-light. Works as a
# standalone per-group job: no SW, vsearch, bcrham, or HMM is re-run.
# ----------------------------------------------------------------------------

def sw_frame_offset(part_antn, sw_antn):
    """Offset of the sw annotation's frame within the partition annotation's frame. Each
    annotation records where its own (indel-reversed) frame puts the v codon, and the partition
    frame is the sw frame with N padding on each side, so the difference is the left pad."""
    return part_antn['codon_positions']['v'] - sw_antn['codon_positions']['v']


def pad_sw_naive(sw_seq, sw_naive, part_seq, ioff):
    """Re-pad a per-sequence sw naive into the partition frame at offset <ioff> (from
    sw_frame_offset()). The partition annotation is padded (N) relative to the sw annotation, so
    comparing the two frames position-wise is a frame shift; everything downstream keys mutations
    by position across cluster members, so they all have to be in the partition frame. Returns
    None if the sw sequence does not sit at <ioff> in <part_seq>, i.e. the two annotations
    disagree on coordinates and the caller should drop this uid's naive."""
    nright = len(part_seq) - ioff - len(sw_seq)
    if ioff < 0 or nright < 0:
        return None
    part_slice = part_seq[ioff : ioff + len(sw_seq)]
    # partis masks the odd base in the padded frame, e.g. a 1-base jf_insertion, so N matches anything
    if part_slice != sw_seq and any(p != N_BASE and p != s for p, s in zip(part_slice, sw_seq)):
        return None
    padded = N_BASE * ioff + sw_naive + N_BASE * nright
    if len(padded) != len(part_seq):  # shm indel: different coord systems, padding cannot align them
        return None
    return padded


def get_antn_key(antn, key, label):
    """The annotation's <key>, with no default. A default would flow onward as a real annotation
    saying something false, e.g. an empty gene name into the heavy junction guard or a zero
    cdr3_length into the heavy merge's length bins. Failed queries carry none of these keys, so skip
    those before asking (partis writes them as invalid stubs of unique_ids and input_seqs)."""
    if key not in antn:
        raise Exception('no \'%s\' in %s annotation for %s (implicit info has to be added when reading)' % (key, label, ':'.join(antn['unique_ids'][:3])))
    return antn[key]


def get_ir_seqs(antn, label):
    """The annotation's indel-reversed seqs, i.e. the ones that line up with naive_seq. There is
    deliberately no input_seqs fallback: input_seqs are not indel-reversed, so substituting them
    shifts every mutation position on any sequence carrying an shm indel."""
    return get_antn_key(antn, 'seqs', label)


def read_refine_inputs(partition_fname, sw_cache_fname):
    """Read an existing partition file and sw-cache (no recompute) and build the
    inputs refine_partition() needs, plus the partition annotations used to write
    full output. Returns a dict with keys: glfo, part_glfo, partition, uid_info,
    uid_sw_naives, uid_rearr_features, uid_part_antns."""
    from partis import utils
    from partis import disjointgrouper
    # refine reads only stored keys
    part_glfo, part_antns, cpath = utils.read_output(partition_fname, dont_add_implicit_info=True)
    disjointgrouper.check_stage_file_complete(partition_fname, part_antns, cpath)  # a truncated input silently shrinks the refined output
    partition = [list(c) for c in (cpath.best() if cpath is not None else [])]
    uid_info, uid_part_antns = {}, {}
    n_failed, n_short = 0, 0
    for antn in part_antns:
        failed = antn.get('invalid', False)  # sw/hmm failures, written as stubs with no annotation
        if failed:
            n_failed += 1
        else:
            naive = get_antn_key(antn, 'naive_seq', 'partition')
            cdr3 = get_antn_key(antn, 'cdr3_length', 'partition')
            iseqs = get_ir_seqs(antn, 'partition')
        for i, uid in enumerate(antn['unique_ids']):
            uid_part_antns[uid] = antn  # write path synthesizes from these, so output stays in the input's padded frame
            if not failed:
                if i < len(iseqs):
                    uid_info[uid] = {'seq': iseqs[i], 'naive': naive, 'cdr3_length': cdr3}
                else:  # fewer seqs than uids, i.e. a malformed annotation
                    n_short += 1
    if n_failed > 0:
        print('  skipped %d failed queries (no annotation) in %s' % (n_failed, partition_fname), flush=True)
    if n_short > 0:
        print('  %s dropped %d uids whose annotation had fewer seqs than unique_ids in %s' % (utils.wrnstr(), n_short, partition_fname), flush=True)
    # they carry no partition-frame seq to pad an sw naive against, and are dropped from the output
    # anyway, so drop them here rather than letting them into grouping decisions
    n_before = sum(len(c) for c in partition)
    partition = [[u for u in c if u in uid_info] for c in partition]
    partition = [c for c in partition if len(c) > 0]
    n_unannotated = n_before - sum(len(c) for c in partition)
    if n_unannotated > 0:
        print('  %s dropped %d partitioned uids with no usable annotation before refining %s' % (utils.wrnstr(), n_unannotated, partition_fname), flush=True)

    sw_glfo, sw_antns, _ = utils.read_output(sw_cache_fname, dont_add_implicit_info=True)
    uid_sw_naives, uid_rearr_features = {}, {}
    n_unalignable = 0
    for antn in sw_antns:  # the sw cache has no failed queries in it (waterer.write_cachefile)
        sw_seqs = get_ir_seqs(antn, 'sw cache')
        sw_naive = get_antn_key(antn, 'naive_seq', 'sw cache')
        vdj = tuple(get_antn_key(antn, '%s_gene' % r, 'sw cache') for r in utils.regions)
        # junction boundaries for the heavy merge guard
        v_3p_del, j_5p_del = get_antn_key(antn, 'v_3p_del', 'sw cache'), get_antn_key(antn, 'j_5p_del', 'sw cache')
        # the rest of the rearrangement, for the heavy split's length veto
        d_5p_del, d_3p_del = get_antn_key(antn, 'd_5p_del', 'sw cache'), get_antn_key(antn, 'd_3p_del', 'sw cache')
        len_vd, len_dj = [len(get_antn_key(antn, '%s_insertion' % b, 'sw cache')) for b in ('vd', 'dj')]
        for i, uid in enumerate(antn['unique_ids']):
            uid_rearr_features[uid] = {'vdj': vdj, 'v_3p_del': v_3p_del, 'j_5p_del': j_5p_del,
                                       'd_5p_del': d_5p_del, 'd_3p_del': d_3p_del,
                                       'len_vd': len_vd, 'len_dj': len_dj}
            if uid not in uid_info or i >= len(sw_seqs):  # nothing to pad against, and an
                continue                                  # unpadded sw naive is in the wrong frame
            naive = pad_sw_naive(sw_seqs[i], sw_naive, uid_info[uid]['seq'],
                                 sw_frame_offset(uid_part_antns[uid], antn))
            if naive is None:  # frames disagree: drop, refine fails closed on missing naives
                n_unalignable += 1
                continue
            uid_sw_naives[uid] = naive
    if n_unalignable > 0:
        print('  %s could not align %d sw naives to the partition frame (dropped)' % (utils.wrnstr(), n_unalignable), flush=True)
    return {'glfo': sw_glfo, 'part_glfo': part_glfo, 'partition': partition, 'uid_info': uid_info,
            'uid_sw_naives': uid_sw_naives, 'uid_rearr_features': uid_rearr_features,
            'uid_part_antns': uid_part_antns}


def read_frozen_refine_inputs(partition_fname, sw_cache_fname):
    """read_refine_inputs() with garbage collection off, and the result frozen so that later
    collections skip it. Call gc.unfreeze() once the result is dropped."""
    was_enabled = gc.isenabled()
    gc.disable()
    try:
        inp = read_refine_inputs(partition_fname, sw_cache_fname)
        gc.freeze()
    finally:
        if was_enabled:
            gc.enable()
    return inp


def write_full_output(outfname, glfo, refined_partition, ant_info, label='refine'):
    """Write a full partis output file (germline-info + annotations + partition)
    for a refined partition. Each cluster's annotation is synthesized from the
    per-uid annotations in <ant_info> via the same no-recompute path partis uses for
    --fast (synthesize_multi_seq_line_from_reco_info). Both callers pass the partition
    step's annotations: synthesis takes the family keys from the first uid and the seqs
    from all of them, so every uid must be in one padded frame (the sw cache is unpadded,
    each sequence in its own germline frame). A cluster whose multi-sequence synthesis
    fails is still emitted, as singletons, rather than dropped, so the written partition
    and annotation list always match, since paired clustering requires an annotation for every
    partition cluster. Uids whose annotation is invalid are dropped up front so one does
    not shatter its cluster. A cluster whose uids are all in one annotation in <ant_info>,
    with no indels, is written from that annotation (whole, or sliced) with no synthesis.
    label: names the calling stage in the drop message, since ha-repartition calls this too.
    Returns counts: n_written, n_dropped, n_fallback, n_fallback_uids."""
    import os
    from partis import utils
    from partis import clusterpath
    from partis import indelutils

    src_iseqs = {}  # id of a source annotation: {uid: index in it}
    whole_ids = set()  # ids of the annotations from _whole_annotation

    def _iseqs(uids):
        iseqs = {}
        for uid in uids:
            src = ant_info[uid]
            if id(src) not in src_iseqs:  # reversed, so a repeated uid keeps its first index
                src_iseqs[id(src)] = {u: i for i, u in reversed(list(enumerate(src['unique_ids'])))}
            iseqs[uid] = src_iseqs[id(src)].get(uid)
        return iseqs

    def _annotate(uids):
        antn = utils.synthesize_multi_seq_line_from_reco_info(uids, ant_info, warn=False, iseqs=_iseqs(uids))
        utils.remove_all_implicit_info(antn)
        utils.add_implicit_info(glfo, antn, reset_indel_genes=True)
        return antn

    def _without_indels(antn):
        antn['indelfos'] = [indelutils.get_empty_indel() for _ in antn['unique_ids']]
        for key in utils.special_indel_columns_for_output:  # writer takes key order from indelfos
            antn.pop(key, None)
        return antn

    def _whole_annotation(uids):
        # the source annotation itself, same result when the cluster is all of it
        src = ant_info[uids[0]]
        if src['unique_ids'] != uids or any(indelutils.has_indels_line(src, i) for i in range(len(uids))):
            return None
        return _without_indels(dict(src))

    def _sliced(uids):
        # slice the stored annotation that holds <uids> instead of rebuilding its implicit info, same result
        src = ant_info[uids[0]]
        if any(ant_info[uid] is not src for uid in uids):
            return None
        iseqs = _iseqs(uids)
        if any(iseqs[uid] is None or indelutils.has_indels_line(src, iseqs[uid]) for uid in uids):  # these need _annotate's reset_indel_genes
            return None
        return _without_indels(utils.synthesize_line_from_iseqs(src, [iseqs[uid] for uid in uids]))

    def _pad_to_uniform_length(antns):
        # pad naive_seqs to uniform length per cdr3 class (a no-op when the input annotations
        # are already uniformly padded, kept as a safety net for inputs that are not)
        maxfo = {}  # cdr3_length: [max_gl_cpos, max_gl_cpos_to_j_end]
        for antn in antns:
            cpos, seqlen = antn['codon_positions']['v'], len(antn['seqs'][0])
            gl_cpos = glfo['cyst-positions'][antn['v_gene']] + max(0, len(antn['fv_insertion']) - antn['v_5p_del'])
            gl_cpos_to_j_end = seqlen - cpos + antn['j_3p_del']
            cdr3 = antn['cdr3_length']
            if cdr3 not in maxfo:
                maxfo[cdr3] = [gl_cpos, gl_cpos_to_j_end]
            else:
                maxfo[cdr3][0] = max(maxfo[cdr3][0], gl_cpos)
                maxfo[cdr3][1] = max(maxfo[cdr3][1], gl_cpos_to_j_end)
        for iantn, antn in enumerate(antns):
            cpos, seqlen = antn['codon_positions']['v'], len(antn['seqs'][0])
            padleft = maxfo[antn['cdr3_length']][0] - cpos
            padright = maxfo[antn['cdr3_length']][1] - (seqlen - cpos)
            if padleft < 0 or padright < 0:  # should never be negative (max minus value)
                raise Exception('bad padding %d %d for cluster %s' % (padleft, padright, antn['unique_ids'][0]))
            if padleft != 0 or padright != 0:
                if id(antn) in whole_ids:  # pad a synthesized copy, not the source annotation
                    antn = antns[iantn] = _annotate(antn['unique_ids'])
                utils.re_pad_atn(padleft, padright, antn, glfo)

    annotation_list, out_partition = [], []
    n_dropped, n_fallback, n_fallback_uids = 0, 0, 0
    first_err = None
    for cluster in refined_partition:
        known = [uid for uid in cluster if uid in ant_info]
        n_dropped += len(cluster) - len(known)  # no annotation at all, so nothing to synthesize from
        good = [uid for uid in known if not ant_info[uid].get('invalid', False)]
        n_dropped += len(known) - len(good)
        if len(good) == 0:
            continue
        try:
            antn = _whole_annotation(good)
            if antn is not None:
                whole_ids.add(id(antn))
            else:
                antn = _sliced(good)
            annotation_list.append(antn if antn is not None else _annotate(good))
            out_partition.append(list(good))
        except Exception as e:  # fall back to singletons on synthesis failure
            first_err = first_err if first_err is not None else repr(e)
            n_fallback += 1
            n_fallback_uids += len(good)
            for uid in good:
                try:
                    annotation_list.append(_annotate([uid]))
                    out_partition.append([uid])
                except Exception as e2:
                    first_err = first_err if first_err is not None else repr(e2)
                    n_dropped += 1
    _pad_to_uniform_length(annotation_list)
    cpath = clusterpath.ClusterPath(partition=out_partition)
    partition_lines = cpath.get_partition_lines()
    outdir = os.path.dirname(outfname)
    if outdir and not os.path.exists(outdir):
        os.makedirs(outdir)
    tmpfname = '%s.tmp%s' % (utils.getprefix(outfname), utils.getsuffix(outfname))  # keeps the suffix, which sets the format
    utils.write_annotations(tmpfname, glfo, annotation_list, utils.annotation_headers,
                            partition_lines=partition_lines)
    os.replace(tmpfname, outfname)  # a write that is cut leaves no output to count as done
    if n_dropped or n_fallback:
        msgs = []
        if n_dropped > 0:
            msgs.append('dropped %d unannotatable uids (invalid annotation)' % n_dropped)
        if n_fallback > 0:
            msgs.append('%d clusters (%d uids) fell back to singletons (synthesis failed)' % (n_fallback, n_fallback_uids))
        print('  %s %s output: %s%s' % (utils.wrnstr(), label, '; '.join(msgs),
                                        ('; first error: %s' % first_err) if first_err else ''), flush=True)
    return {'n_written': len(annotation_list), 'n_dropped': n_dropped,
            'n_fallback': n_fallback, 'n_fallback_uids': n_fallback_uids}


# ----------------------------------------------------------------------------
# Locus-level orchestration over the disjoint-groups manifest (mirrors the
# ha_repartition module). The unit is the group (refine is pure-python, no per-cluster
# fan-out), so the prepare step only caches the locus-wide threshold; assemble is assemble_groups.
# ----------------------------------------------------------------------------
def refine_bundles(specs, n_bundles, serial_min_seqs):
    """(serial, parallel) lists of (job_start, job_count) slices of <specs>. Each group with at least
    <serial_min_seqs> sequences is a one-group serial bundle; the groups between them are split into
    contiguous bundles of at most ceil(len(specs) / n_bundles) groups."""
    if len(specs) == 0:
        return [], []
    bundle_size = int(math.ceil(len(specs) / float(n_bundles)))
    serial, parallel, run_start = [], [], 0
    for i_end in [i for i, spec in enumerate(specs) if spec['group']['sequence_count'] >= serial_min_seqs] + [len(specs)]:
        parallel.extend((s, min(bundle_size, i_end - s)) for s in range(run_start, i_end, bundle_size))
        if i_end < len(specs):
            serial.append((i_end, 1))
        run_start = i_end + 1
    return serial, parallel


def bundle_marker_fname(disjoint_dir, job_start):
    # done-marker for the group slice starting at <job_start>, written by the slice and looked
    # for by whatever dispatched it ('*' globs)
    return '%s/refine-bundle-%s.done' % (disjoint_dir, job_start)


def remove_intermediates(disjoint_dir, locus):
    # the threshold cache and the bundle markers, which nothing reads once the groups are assembled
    import glob
    from . import utils
    utils.clean_files([locuswide_threshold_fname(disjoint_dir, locus)] + glob.glob(bundle_marker_fname(disjoint_dir, '*')), expect_missing=True)


def group_specs(disjoint_dir, groups, locus):
    """Per-group refine I/O paths. Refine runs on the HA re-partition if it exists,
    else the vsearch partition; output is partition-refine-<locus>.yaml. Raises if any group
    is missing its input partition or sw-cache (array slices index into the returned list)."""
    from partis import disjointgrouper
    specs, missing = [], []
    n_harep = n_vsearch = 0
    for group in groups:
        fasta_dir = os.path.dirname(group['fasta_path'])
        harep_p = '%s/%s/%s' % (disjoint_dir, fasta_dir, disjointgrouper.stage_fname(disjointgrouper.STAGE_HAREP, locus))
        vsearch_p = '%s/%s/%s' % (disjoint_dir, fasta_dir, disjointgrouper.stage_fname(disjointgrouper.STAGE_VSEARCH, locus))
        sw = '%s/%s/%s' % (disjoint_dir, fasta_dir, disjointgrouper.group_sw_cache_fname(locus))
        inp = harep_p if os.path.exists(harep_p) else vsearch_p  # existence is the ha-repartition completion signal
        if not (os.path.exists(inp) and os.path.exists(sw)):
            missing.append(group)
            continue
        if inp == harep_p:
            n_harep += 1
        else:
            n_vsearch += 1
        refined_rel = '%s/%s' % (fasta_dir, disjointgrouper.stage_fname(disjointgrouper.STAGE_REFINE, locus))
        specs.append({'group': group, 'input': inp, 'sw_cache': sw,
                      'refined_out': '%s/%s' % (disjoint_dir, refined_rel),
                      'refined_rel': refined_rel})
    disjointgrouper.require_group_inputs(missing, len(groups), 'partition-refine', 'input partition (ha-repartition or vsearch) or group sw cache')
    if n_vsearch > 0:  # any vsearch input means ha-repartition did not run
        from partis import utils
        print('  %s refine input: %d groups from ha-repartition, %d from vsearch (run ha-repartition first to refine its output)'
              % (utils.wrnstr(), n_harep, n_vsearch), flush=True)
    return specs


def _group_within_hammings(spec):
    # one group's within-cluster naive hammings, and what reading the group printed
    with contextlib.redirect_stdout(io.StringIO()) as out:
        inp = read_frozen_refine_inputs(spec['input'], spec['sw_cache'])
        hammings = within_cluster_naive_hammings(inp['partition'], inp['uid_sw_naives'])
        del inp  # one group in memory at a time
        gc.unfreeze()
    return hammings, out.getvalue()


def estimate_locuswide_threshold(specs, n_procs=1, memory_bytes=None):
    """Estimate the naive threshold over the full-locus partition (all cdr3 groups in <specs>
    merged), reading n_procs groups at a time within <memory_bytes>. A global statistic, so estimate once here and pass
    into each per-group refine rather than letting refine_partition estimate it per-group."""
    from . import utils
    within_hammings = []
    for hammings, printed in utils.map_groups(_group_within_hammings, [(spec,) for spec in specs], n_procs, [[spec['input'], spec['sw_cache']] for spec in specs], memory_bytes):
        print(printed, end='', flush=True)
        within_hammings.extend(hammings)
    return naive_threshold_from_hammings(within_hammings)


def locuswide_threshold_fname(disjoint_dir, locus):
    return '%s/naive-threshold-%s.json' % (disjoint_dir, locus)


def locuswide_threshold(disjoint_dir, specs, locus, overwrite=False, estimate=True, n_procs=1, memory_bytes=None):
    """Locus-wide naive threshold, cached beside the manifest, None where nothing reads it.

    Invalidated by a change in the spec count or in any input's mtime.
    estimate: if False, raise when the cache is missing or stale rather than estimate.
    n_procs, memory_bytes: groups read at a time when estimating, and the bytes they may hold.
    """
    from . import utils
    if len(specs) == 0 or not utils.has_d_gene(locus):
        return None
    mtimes = [os.path.getmtime(spec['input']) for spec in specs]
    signal = {'n_specs': len(specs), 'input_mtime_max': max(mtimes), 'input_mtime_sum': sum(mtimes)}
    fname = locuswide_threshold_fname(disjoint_dir, locus)
    found = os.path.exists(fname)
    if not overwrite and found:
        with open(fname) as tfile:
            cfo = json.load(tfile)
        if all(cfo.get(key) == val for key, val in signal.items()):
            return float(cfo['threshold'])
        if estimate:
            print('  locus-wide threshold cache is stale, re-estimating: %s' % fname, flush=True)
    if not estimate:
        raise Exception('locus-wide threshold cache %s %s (run create-partition-refine-jobs first)' % (fname, 'is stale' if found else 'does not exist'))
    cfo = dict(signal, threshold=repr(estimate_locuswide_threshold(specs, n_procs=n_procs, memory_bytes=memory_bytes)))  # repr so the float round trips exactly
    tmpfname = '%s.tmp.%d' % (fname, os.getpid())  # atomic, so concurrent slices race without corrupting
    with open(tmpfname, 'w') as tfile:
        json.dump(cfo, tfile)
    os.replace(tmpfname, fname)
    return float(cfo['threshold'])


def validate_mute_freq_tables(mfdir):
    """Check the per-gene mute-freqs tables in <mfdir> are there. Any locus can have them; the
    shared-descent split is the only consumer today. Raises rather than falling back: without them
    the split would silently revert to estimating frequencies over its own input, which is the
    scope dependence reading them removes."""
    import glob
    if not os.path.isdir(mfdir) or len(glob.glob('%s/*.csv' % mfdir)) == 0:
        raise Exception('no per-gene mutation frequency tables in %s. a parameter dir merged before '
                        'mute-freqs merging existed will not have them, so re-merge into a fresh dir.' % mfdir)


def run_jobs(specs, naive_threshold=None, overwrite=False, locus=None, parameter_dir=None,
             length_veto_min_shared=LENGTH_VETO_MIN_SHARED, mute_freq_dir=None):
    """Run refinement on a list of group specs (from group_specs), writing each group's
    refined partition, with the production defaults (singleton-skip, junction guard, vdj
    override) that the standalone CLI and integrated pipeline both use. Groups whose
    refined output already exists are skipped unless <overwrite>. The naive threshold
    defaults to a locus-wide estimate over <specs>; when running a slice, pass one
    estimated over the full group list. Passing <locus> skips that estimate on a locus with
    no D gene, where no operator reads it, and pins the heavy/light fork for every group.
    <parameter_dir> is the locus-level parameter dir, and is passed straight through: refine
    derives the heavy split's length veto from it.

    mute_freq_dir: required, both chains read it."""
    from argparse import Namespace
    from partis import utils
    oargs = Namespace(overwrite=overwrite)
    heavy = locus is None or utils.has_d_gene(locus)
    if naive_threshold is None and heavy:
        naive_threshold = estimate_locuswide_threshold(specs)
    light_chain = None if locus is None else not heavy  # locus wins over the per-group d-gene test
    totals, n_run = defaultdict(int), 0
    tlocus = time.time()
    for spec in specs:
        # says what it skipped, and a zero-length output is removed and re-made rather than counted as done
        if utils.output_exists(oargs, spec['refined_out'], outlabel='refine', offset=4):
            continue
        tgroup = time.time()
        inp = read_frozen_refine_inputs(spec['input'], spec['sw_cache'])
        refined = refine_partition(
            inp['partition'], inp['uid_info'], inp['uid_sw_naives'],
            uid_rearr_features=inp['uid_rearr_features'],
            naive_threshold=naive_threshold, light_chain=light_chain,
            parameter_dir=parameter_dir, length_veto_min_shared=length_veto_min_shared,
            skip_singleton_merge=True, verbose=False,
            mute_freq_dir=mute_freq_dir, uid_part_antns=inp['uid_part_antns'],
            # gene calls on uid_part_antns are partition-frame (from spec['input']), so the glfo
            # that resolves them has to be part_glfo, not the sw glfo inp['glfo'] (sw_cache_fname)
            glfo=inp['part_glfo'])
        cfo = write_full_output(spec['refined_out'], inp['part_glfo'], refined, inp['uid_part_antns'])
        del inp, refined  # before the next group is read
        gc.unfreeze()
        print('  timing: group %s total %.2f s' % (os.path.dirname(spec['refined_rel']), time.time() - tgroup), flush=True)
        n_run += 1
        for key, val in cfo.items():
            totals[key] += val
    print('  timing: %d groups total %.2f s' % (n_run, time.time() - tlocus), flush=True)
    if totals['n_dropped'] > 0 or totals['n_fallback'] > 0:  # per-group counts are easy to miss, so total them
        print('  %s refine output over %d groups: dropped %d unannotatable uids, %d clusters (%d uids) fell back to singletons'
              % (utils.wrnstr(), n_run, totals['n_dropped'], totals['n_fallback'], totals['n_fallback_uids']), flush=True)
