import random

import pytest

from partis import annotationclustering, utils


def annotation(uid, vd_insertion, d_seq, dj_insertion, cdr3_length=30, v_gene='v0', j_gene='j0'):
    return {'unique_ids' : [uid], 'cdr3_length' : cdr3_length, 'v_gene' : v_gene, 'j_gene' : j_gene, 'vd_insertion' : vd_insertion, 'd_qr_seqs' : [d_seq], 'dj_insertion' : dj_insertion}


def as_info(lines):
    return {l['unique_ids'][0] : l for l in lines}


def seq_by_seq_vollmers(info, threshold, debug=False):
    """ The clustering as one loop over seqs per cluster, which vollmers() has to reproduce, order and debug lines included. """
    def d_plus_insertions(uid):
        return info[uid]['vd_insertion'] + info[uid]['d_qr_seqs'][0] + info[uid]['dj_insertion']

    def from_same_lineage(cluster, uid):
        for clid in cluster:
            if any(info[clid][k] != info[uid][k] for k in ('cdr3_length', 'v_gene', 'j_gene')):
                continue
            cl_seq, u_seq = d_plus_insertions(clid), d_plus_insertions(uid)
            if len(cl_seq) == len(u_seq) and utils.hamming_fraction(cl_seq, u_seq) - (1. - threshold) <= 1e-9:
                return True
        return False

    print('  vj-cdr3 clustering %d sequences with threshold %.3f' % (len(info), threshold))
    unclustered, partition = list(info.keys()), []
    while len(unclustered) > 0:
        if debug:
            print('  starting cluster %d' % len(partition))
        cluster = [unclustered.pop(0)]
        while True:
            last_size = len(cluster)
            for uid in list(unclustered):
                if from_same_lineage(cluster, uid):
                    if debug:
                        print('     adding', uid)
                    cluster.append(uid)
            unclustered = [u for u in unclustered if u not in cluster[last_size:]]
            if last_size == len(cluster):
                break
            if debug:
                print('    running again (%d --> %d)' % (last_size, len(cluster)))
        partition.append(cluster)
    return partition


def random_info(seed, n_families, mean_size, mut_prob, ambig_prob, n_genes, lengths):
    rng = random.Random(seed)
    lines = []
    for ifam in range(n_families):
        seq_len = rng.choice(lengths)
        naive = ''.join(rng.choice('ACGT') for _ in range(seq_len))
        cut1 = rng.randint(0, seq_len)
        cut2 = rng.randint(cut1, seq_len)
        v_gene, j_gene, cdr3_length = 'v%d' % rng.randrange(n_genes), 'j%d' % rng.randrange(n_genes), seq_len + rng.choice([18, 21])
        for imem in range(1 + int(rng.expovariate(1. / mean_size))):
            seq = ''.join(rng.choice('ACGT') if rng.random() < mut_prob else ('N' if rng.random() < ambig_prob else ch) for ch in naive)
            lines.append(annotation('f%d-m%d' % (ifam, imem), seq[:cut1], seq[cut1:cut2], seq[cut2:], cdr3_length=cdr3_length, v_gene=v_gene, j_gene=j_gene))
    rng.shuffle(lines)
    return as_info(lines)


def clustering_lines(capsys):
    return [l for l in capsys.readouterr().out.split('\n') if 'vjcdr3 time' not in l]


@pytest.mark.parametrize('seed, n_families, mean_size, mut_prob, ambig_prob, n_genes, lengths', [
    (1, 150, 3., 0.05, 0., 3, [9, 10, 12, 30]),
    (2, 150, 3., 0.15, 0.05, 2, [0, 1, 5, 10, 20]),  # empty and ambiguous seqs, lengths where 1 - threshold is a float edge
    (3, 30, 25., 0.10, 0.02, 1, [10, 15]),  # few classes, clusters built over several passes
], ids=['plain', 'empty-ambiguous', 'chained'])
@pytest.mark.parametrize('threshold', [0.5, 0.8, 0.9, 1.0])
def test_same_partition_order_and_debug_lines_as_seq_by_seq(capsys, seed, n_families, mean_size, mut_prob, ambig_prob, n_genes, lengths, threshold):
    info = random_info(seed, n_families, mean_size, mut_prob, ambig_prob, n_genes, lengths)
    expected = seq_by_seq_vollmers(info, threshold, debug=True)
    expected_lines = clustering_lines(capsys)
    assert 1 < len(expected) < len(info)  # else the case tests nothing
    assert annotationclustering.vollmers(info, threshold, debug=True) == expected
    assert clustering_lines(capsys) == expected_lines


def test_member_order_follows_the_passes():
    info = as_info([annotation('far', '', 'AAAAAAAAAA', ''), annotation('end', '', 'CCCCCCCCGG', ''), annotation('start', '', 'CCCCCCCCCC', ''),
                    annotation('middle', '', 'CCCCCCCCCG', '')])
    # at 0.85 one difference in ten joins and two don't: 'end' gets 'middle' in the first pass, and 'start' (which comes before 'middle') only in the second
    assert annotationclustering.vollmers(info, 0.85) == [['far'], ['end', 'middle', 'start']]
    # three passes: each seq is one difference from the next one only
    info = as_info([annotation('first', '', 'CCCCCCCCCC', ''), annotation('fourth', '', 'CCCCCCCGGG', ''), annotation('third', '', 'CCCCCCCCGG', ''),
                    annotation('second', '', 'CCCCCCCCCG', '')])
    assert annotationclustering.vollmers(info, 0.85) == [['first', 'second', 'third', 'fourth']]


@pytest.mark.parametrize('threshold, n_differ, seq_len, joined', [
    (0.9, 1, 10, True), (0.9, 3, 30, True), (0.8, 6, 30, True),  # exactly at the threshold, where 1 - threshold isn't exact in floating point
    (0.9, 2, 10, False), (0.8, 7, 30, False),
], ids=['0.9-1-of-10', '0.9-3-of-30', '0.8-6-of-30', '0.9-2-of-10', '0.8-7-of-30'])
def test_pair_at_the_threshold_is_joined(threshold, n_differ, seq_len, joined):
    info = as_info([annotation('a', '', 'A' * seq_len, ''), annotation('b', '', 'C' * n_differ + 'A' * (seq_len - n_differ), '')])
    assert annotationclustering.vollmers(info, threshold) == ([['a', 'b']] if joined else [['a'], ['b']])


@pytest.mark.parametrize('other', [{'cdr3_length' : 33}, {'v_gene' : 'v1'}, {'j_gene' : 'j1'}], ids=['cdr3-length', 'v-gene', 'j-gene'])
def test_equal_seqs_of_different_classes_stay_apart(other):
    info = as_info([annotation('a', 'AC', 'GTAC', 'GT'), annotation('b', 'AC', 'GTAC', 'GT', **other)])
    assert annotationclustering.vollmers(info, 0.5) == [['a'], ['b']]


def test_only_the_joined_seq_counts_not_its_split():
    info = as_info([annotation('a', 'AC', 'GTAC', 'GT'), annotation('b', '', 'ACGTACG', 'T'), annotation('c', 'AC', 'GTAC', 'G')])
    assert annotationclustering.vollmers(info, 1.0) == [['a', 'b'], ['c']]  # 'c' is one base shorter


def test_ambiguous_positions_are_skipped_and_empty_seqs_join():
    info = as_info([annotation('a', '', 'ACGTN', ''), annotation('b', '', 'ACGTA', ''), annotation('c', '', 'NCGTC', ''), annotation('all-n', '', 'NNNNN', '', v_gene='v1'),
                    annotation('other', '', 'GGGGG', '', v_gene='v1'), annotation('empty1', '', '', '', v_gene='v2'), annotation('empty2', '', '', '', v_gene='v2')])
    # 'b' and 'c' differ at the last position, and each equals 'a' where neither is ambiguous
    assert annotationclustering.vollmers(info, 1.0) == [['a', 'b', 'c'], ['all-n', 'other'], ['empty1', 'empty2']]


@pytest.mark.parametrize('gap', ['-', '.'])
def test_gap_positions_are_skipped(gap):
    info = as_info([annotation('a', '', 'AC%sTA' % gap, ''), annotation('b', '', 'ACGTA', ''), annotation('c', '', 'ACCTC', '')])
    assert annotationclustering.vollmers(info, 1.0) == [['a', 'b'], ['c']]  # 'a' differs from 'b' at the gap only


def test_equal_seqs_are_compared_once(monkeypatch):
    sizes = []
    matching_neighbors = annotationclustering.matching_neighbors
    monkeypatch.setattr(annotationclustering, 'matching_neighbors', lambda seqs, *args: sizes.append(len(seqs)) or matching_neighbors(seqs, *args))
    info = as_info([annotation('s%d' % i, '', '', 'AG' if i % 2 else 'AC') for i in range(40)])
    assert annotationclustering.vollmers(info, 1.0) == [['s%d' % i for i in range(0, 40, 2)], ['s%d' % i for i in range(1, 40, 2)]]
    assert sizes == [2]


def test_threshold_above_one_joins_nothing():
    info = as_info([annotation('a', '', 'ACGT', ''), annotation('b', '', 'ACGT', ''), annotation('c', '', '', '', v_gene='v1')])
    assert annotationclustering.vollmers(info, 1.5) == [['a'], ['b'], ['c']]


def test_no_annotations():
    assert annotationclustering.vollmers({}, 0.8) == []


def test_several_blocks_give_the_same_neighbors(monkeypatch):
    info = random_info(4, 40, 6., 0.1, 0.02, 1, [12])
    expected = annotationclustering.vollmers(info, 0.8)
    assert 1 < len(expected) < len(info)  # else the case tests nothing
    monkeypatch.setattr(annotationclustering, 'BLOCK_BYTES', 1)  # one seq per block
    assert annotationclustering.vollmers(info, 0.8) == expected


def test_multi_seq_annotation_raises():
    line = annotation('a', '', 'ACGT', '')
    line['unique_ids'] = ['a', 'b']
    with pytest.raises(Exception, match='need to have length 1'):
        annotationclustering.vollmers({'a' : line}, 0.8)
