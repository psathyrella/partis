#!/usr/bin/env python
# Checks how simulation handles a gene with no per-base mutation counts of its own (e.g. a new allele): paramutils.convert_counts_at_differing_positions() on
# hand-built counts, and recombinator.Recombinator.read_mute_freq_stuff() on a small hand-built parameter dir (which gene's counts it reads, and that a gene with
# its own counts gets them unchanged). Builds everything itself rather than running partis, so it takes a second and doesn't need binaries.
#   ./test/convert-mute-counts.py
from __future__ import absolute_import, division, unicode_literals
from __future__ import print_function
import contextlib
import csv
import io
import os
import shutil
import sys
import tempfile

sys.path.insert(1, os.path.dirname(os.path.abspath(__file__)) + '/..')
from partis import paramutils
from partis import recombinator
from partis import utils

# ----------------------------------------------------------------------------------------
def check(label, condition, detail=''):
    print('    %s  %-66s %s' % (utils.color('green', 'ok ') if condition else utils.color('red', 'FAIL'), label, detail))
    return condition

# ----------------------------------------------------------------------------------------
def close(d1, d2):
    return set(d1) == set(d2) and all(abs(d1[k] - d2[k]) < utils.eps for k in d1)

# ----------------------------------------------------------------------------------------
def conversion_checks():
    passed = []
    # source germline AACGT, own germline ACCGNA (one base longer): position 1 differs (A vs C), 0, 2 and 3 are equal, 4 has an N in <own_seq>, 5 is past the end of <source_seq>, and 6 is past both
    source_seq, own_seq = 'AACGT', 'ACCGNA'
    counts = {
        0 : {'A' : 900, 'C' : 10, 'G' : 80, 'T' : 10},  # substitutions from A: C 10, G 80, T 10
        1 : {'A' : 950, 'C' : 20, 'G' : 20, 'T' : 10},  # from A: C 20, G 20, T 10 (pooled with position 0: C 30, G 100, T 20)
        2 : {'A' : 3, 'C' : 990, 'G' : 4, 'T' : 3},  # from C: A 3, G 4, T 3 (10 in total)
        3 : {'A' : 1, 'C' : 1, 'G' : 997, 'T' : 1},  # from G: 3 in total, below min_substitution_counts
        4 : {'A' : 5, 'C' : 5, 'G' : 5, 'T' : 985},
        5 : {'A' : 0, 'C' : 0, 'G' : 0, 'T' : 0},
        6 : {'A' : 1, 'C' : 2, 'G' : 3, 'T' : 4},
    }
    subst = paramutils.get_substitution_counts(counts, source_seq)
    passed.append(check('substitution counts from A pool positions 0 and 1', subst['A'] == {'A' : 0, 'C' : 30, 'G' : 100, 'T' : 20}, str(subst['A'])))
    passed.append(check('no substitution counts from a position past the germline', sum(subst['T'].values()) == 15, str(subst['T'])))  # only position 4 (germline T)
    fracs = paramutils.get_target_fractions(subst, 'C')
    passed.append(check('target fractions from C at exactly min_substitution_counts', close(fracs, {'A' : 0.3, 'C' : 0., 'G' : 0.4, 'T' : 0.3}), str(fracs)))
    fracs = paramutils.get_target_fractions(subst, 'G')
    passed.append(check('target fractions from G below min_substitution_counts: uniform', close(fracs, {'A' : 1. / 3, 'C' : 1. / 3, 'G' : 0., 'T' : 1. / 3}), str(fracs)))

    new_counts = paramutils.convert_counts_at_differing_positions(counts, source_seq, own_seq)
    # position 1: own base C, so its targets are A, G, T, with the source gene's fractions from C (A 0.3, G 0.4, T 0.3) times the position's 50 mutated observations (all non-A counts); C keeps A's 950
    passed.append(check('differing position: mutated observations divided by fractions from the own base', close(new_counts[1], {'A' : 15., 'C' : 950, 'G' : 20., 'T' : 15.}), str(new_counts[1])))
    passed.append(check('differing position: no target gets the source base\'s unmutated count', max(c for n, c in new_counts[1].items() if n != 'C') < 50, ''))
    for pos, label in [(0, 'equal position'), (2, 'equal position'), (3, 'equal position'), (4, 'N in the own sequence'), (5, 'past the end of the source sequence (zero counts)'), (6, 'past the end of both')]:
        passed.append(check('%s (%d): unchanged' % (label, pos), new_counts[pos] == counts[pos], str(new_counts[pos])))
    passed.append(check('same positions as the input', set(new_counts) == set(counts), ''))
    zero_counts = {0 : {n : 0 for n in utils.nukes}, 1 : {n : 0 for n in utils.nukes}}
    new_zero = paramutils.convert_counts_at_differing_positions(zero_counts, 'AA', 'AC')
    passed.append(check('all-zero counts: uniform fallback, nothing to divide', close(new_zero[1], {'A' : 0., 'C' : 0, 'G' : 0., 'T' : 0.}), str(new_zero[1])))
    return passed

# ----------------------------------------------------------------------------------------
TEMPLATE, OTHER, NEW = 'IGHV3-23*01', 'IGHV3-23*04', 'IGHV3-23*01+A1C'
SEQS = {TEMPLATE : 'AACGT', OTHER : 'AACGA', NEW : 'ACCGT'}
GENE_COUNTS = {TEMPLATE : 100, OTHER : 200}  # OTHER has more, so count order alone would pick it

# ----------------------------------------------------------------------------------------
def write_parameter_dir(pdir):
    utils.mkdir(pdir + '/mute-freqs')
    cols = ['position', 'mute_freq', 'lo_err', 'hi_err'] + [c for n in utils.nukes for c in (n, n+'_obs', n+'_lo_err', n+'_hi_err')]
    for gene, seq in [(TEMPLATE, SEQS[TEMPLATE]), (OTHER, SEQS[OTHER])]:
        with open('%s/mute-freqs/%s.csv' % (pdir, utils.sanitize_name(gene)), utils.csv_wmode()) as cfile:
            writer = csv.DictWriter(cfile, cols)
            writer.writeheader()
            for pos, gl_base in enumerate(seq):
                obs = {n : (900 if n == gl_base else 30 + 10 * utils.nukes.index(n)) for n in utils.nukes}
                tot = sum(obs.values())
                row = {'position' : pos, 'mute_freq' : 1 - obs[gl_base] / float(tot), 'lo_err' : 0., 'hi_err' : 0.}
                for n in utils.nukes:
                    row.update({n : obs[n] / float(tot), n+'_obs' : obs[n], n+'_lo_err' : 0., n+'_hi_err' : 0.})
                writer.writerow(row)
    for region, gcounts in [('v', GENE_COUNTS), ('d', {'IGHD1-1*01' : 300}), ('j', {'IGHJ4*02' : 300})]:
        with open('%s/%s_gene-probs.csv' % (pdir, region), utils.csv_wmode()) as gfile:
            writer = csv.DictWriter(gfile, [region + '_gene', 'count'])
            writer.writeheader()
            for gene, count in sorted(gcounts.items()):
                writer.writerow({region + '_gene' : gene, 'count' : count})
    with open('%s/%s' % (pdir, utils.mute_freq_sum_fname), utils.csv_wmode()) as sfile:
        writer = csv.DictWriter(sfile, ['region', 'sum', 'n_seqs'])
        writer.writeheader()
        for region in ['all'] + utils.regions:
            writer.writerow({'region' : region, 'sum' : 100., 'n_seqs' : 1000})

# ----------------------------------------------------------------------------------------
class FakeArgs(object):
    mutate_from_scratch = False
    no_per_base_mutation = False
    min_observations_per_gene = 20

# ----------------------------------------------------------------------------------------
def make_recombinator(pdir, workdir, glfo_seqs):  # just the attributes read_mute_freq_stuff() uses, so it doesn't need a whole simulation setup (<workdir> is empty, and Recombinator.__del__() removes it)
    reco = recombinator.Recombinator.__new__(recombinator.Recombinator)
    reco.args, reco.shm_parameter_dir, reco.workdir = FakeArgs(), pdir, workdir
    reco.glfo = {'seqs' : {'v' : dict(glfo_seqs), 'd' : {}, 'j' : {}}}
    reco.all_mute_freqs, reco.all_mute_counts, reco.overall_gene_counts, reco.parameter_dir_glfos = {}, {}, None, {}
    return reco

# ----------------------------------------------------------------------------------------
def recombinator_checks():
    passed = []
    workdir = tempfile.mkdtemp(prefix='convert-mute-counts-')
    try:
        pdir = workdir + '/params'
        write_parameter_dir(pdir)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            own_counts, _ = paramutils.read_mute_counts(pdir, OTHER, 'igh')
            reco = make_recombinator(pdir, tempfile.mkdtemp(prefix="convert-mute-counts-reco-"), SEQS)
            reco_own = reco.get_mute_counts(OTHER)
            reco_new = reco.get_mute_counts(NEW)
            order = reco.order_per_base_extra_genes(NEW, [OTHER, TEMPLATE])
            reco_nogl = make_recombinator(pdir, tempfile.mkdtemp(prefix="convert-mute-counts-reco-"), {NEW : SEQS[NEW]})  # template in neither germline set
            nogl_new = reco_nogl.get_mute_counts(NEW)
        passed.append(check('gene with its own counts: unchanged', reco_own == own_counts, ''))
        passed.append(check('new allele: template first, although another allele has more counts', order == [TEMPLATE, OTHER], str(order)))
        template_counts, _ = paramutils.read_mute_counts(pdir, TEMPLATE, 'igh')
        passed.append(check('new allele: template\'s counts at positions where the bases agree', all(reco_new[p] == template_counts[p] for p in [0, 2, 3, 4]), ''))
        passed.append(check('new allele: converted where they differ (position 1, template A, new C)', reco_new[1]['A'] < 100 and reco_new[1]['C'] == 900, str(reco_new[1])))
        passed.append(check('no germline sequence for the source gene: most-counted base used, with a warning', nogl_new == reco_new and 'no germline sequence for' in out.getvalue(), ''))
        GENE_COUNTS[TEMPLATE] = 5  # below min_observations_per_gene, so the template doesn't go first
        write_parameter_dir(pdir)
        with contextlib.redirect_stdout(io.StringIO()):
            reco = make_recombinator(pdir, tempfile.mkdtemp(prefix="convert-mute-counts-reco-"), SEQS)
            reco.get_mute_counts(OTHER)  # reads the gene counts
            order = reco.order_per_base_extra_genes(NEW, [OTHER, TEMPLATE])
        passed.append(check('template with too few counts: count order', order == [OTHER, TEMPLATE], str(order)))
        with contextlib.redirect_stdout(io.StringIO()):
            order = reco.order_per_base_extra_genes(NEW, [OTHER])
        passed.append(check('template not among the replacement genes: not added', order == [OTHER], str(order)))
    finally:
        shutil.rmtree(workdir)
    return passed

# ----------------------------------------------------------------------------------------
if __name__ == '__main__':
    print('  convert_counts_at_differing_positions():')
    passed = conversion_checks()
    print('  read_mute_freq_stuff() on a hand-built parameter dir:')
    passed += recombinator_checks()
    print('  %d/%d checks passed' % (sum(passed), len(passed)))
    sys.exit(0 if all(passed) else 1)
