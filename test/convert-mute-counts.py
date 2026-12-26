#!/usr/bin/env python
# Checks how simulation handles a gene with no per-base mutation counts of its own (e.g. a new allele): paramutils.convert_counts_at_differing_positions()
# and align_counts_to_own_seq() on hand-built counts, and recombinator.Recombinator.get_mute_counts() and order_per_base_extra_genes() on a small
# hand-built parameter dir (which gene's counts it reads, and that a gene with its own counts gets them unchanged). Builds everything itself rather than running partis,
# so it takes a few seconds and needs no partis binaries, only mafft (for the alignments).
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
from partis import glutils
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
        3 : {'A' : 2, 'C' : 1, 'G' : 997, 'T' : 0},  # from G: 3 in total, below min_substitution_counts (and uneven, so the uniform fallback differs from the measured fractions)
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
    for pos, label in [(0, 'equal position'), (2, 'equal position'), (3, 'equal position'), (4, 'N in the own sequence'), (5, 'past the end of the source sequence (zero counts)'), (6, 'past the end of both')]:
        passed.append(check('%s (%d): unchanged' % (label, pos), new_counts[pos] == counts[pos], str(new_counts[pos])))
    passed.append(check('same positions as the input', set(new_counts) == set(counts), ''))
    # source GA, own GG: the source gene has only 3 substitutions from G (position 0), below min_substitution_counts, so position 1's 3 mutated observations go 1 to each of G's targets
    few_counts = {0 : {'A' : 1, 'C' : 1, 'G' : 997, 'T' : 1}, 1 : {'A' : 990, 'C' : 1, 'G' : 1, 'T' : 1}}
    new_few = paramutils.convert_counts_at_differing_positions(few_counts, 'GA', 'GG')
    passed.append(check('below min_substitution_counts: mutations spread evenly over the targets', close(new_few[1], {'A' : 1., 'C' : 1., 'G' : 990, 'T' : 1.}), str(new_few[1])))
    return passed

# ----------------------------------------------------------------------------------------
def alignment_checks():  # align_counts_to_own_seq() and convert_counts_for_own_seq() with an indel between the two germlines (long enough that mafft has one obvious alignment)
    passed = []
    source_seq = 'ACGTTGCAAGCTTACGGATCCAGT'
    ins_seq = source_seq[:10] + 'A' + source_seq[10:]  # own sequence with an extra A between source positions 9 (G) and 10 (C)
    del_seq = source_seq[:10] + source_seq[11:]  # own sequence without source position 10 (C)
    counts = {p : {n : (900 if n == b else 10 * (1 + utils.nukes.index(n))) for n in utils.nukes} for p, b in enumerate(source_seq)}  # non-germline A 10, C 20, G 30, T 40
    for p in counts:
        counts[p]['pos'] = p  # so the checks can see which source position a count came from (not a base, so the functions below ignore it)
    subst = paramutils.get_substitution_counts(counts, source_seq)
    mutated = [sum(counts[p][n] for n in utils.nukes if n != b) for p, b in enumerate(source_seq)]
    mean_mutated = sum(mutated) / float(len(mutated))
    with contextlib.redirect_stdout(io.StringIO()):
        ins_counts, ins_source = paramutils.align_counts_to_own_seq(counts, source_seq, ins_seq, subst)
        del_counts, del_source = paramutils.align_counts_to_own_seq(counts, source_seq, del_seq, subst)
        same_counts, same_source = paramutils.align_counts_to_own_seq(counts, source_seq, source_seq, subst)
        conv_ins = paramutils.convert_counts_for_own_seq(counts, source_seq, ins_seq)
    passed.append(check('same sequence: counts unchanged', same_counts == counts and same_source == source_seq, ''))
    def no_align(seq1, seq2):
        raise Exception('aligned two sequences of the same length')
    real_align, utils.align_seqs = utils.align_seqs, no_align
    try:
        samelen_seq = source_seq[:10] + 'T' + source_seq[11:]  # one substitution
        samelen_counts, _ = paramutils.align_counts_to_own_seq(counts, source_seq, samelen_seq, subst)
        not_aligned = samelen_counts == counts
    except Exception:
        not_aligned = False
    finally:
        utils.align_seqs = real_align
    passed.append(check('same length: not aligned, positions taken to line up', not_aligned, ''))
    passed.append(check('insertion: positions before it map to the same source positions', all(ins_counts[p]['pos'] == p for p in range(10)), ''))
    passed.append(check('insertion: positions after it map one source position back', all(ins_counts[p]['pos'] == p - 1 for p in range(11, len(ins_seq))), ''))
    fracs = paramutils.get_target_fractions(subst, 'A')
    passed.append(check('insertion: inserted position gets the pooled fractions from its base, at the mean mutated count', close(ins_counts[10], {t : mean_mutated * fracs[t] for t in utils.nukes}), str(ins_counts[10])))
    passed.append(check('insertion: source base N at the inserted position', ins_source == source_seq[:10] + 'N' + source_seq[10:], ins_source))
    passed.append(check('deletion: positions after it map one source position on', all(del_counts[p]['pos'] == p + 1 for p in range(10, len(del_seq))) and all(del_counts[p]['pos'] == p for p in range(10)), ''))
    passed.append(check('deletion: source base at each own position', del_source == del_seq, del_source))
    passed.append(check('convert after aligning: equal bases unchanged, inserted position kept', all(conv_ins[p] == ins_counts[p] for p in ins_counts), ''))
    return passed

# ----------------------------------------------------------------------------------------
TEMPLATE, OTHER, NEW = 'IGHV3-23*01', 'IGHV3-23*04', 'IGHV3-23*01+A1C'
SEQS = {TEMPLATE : 'AACGT', OTHER : 'AACGA', NEW : 'ACCGT'}

# ----------------------------------------------------------------------------------------
def write_parameter_dir(pdir, gene_counts, seqs=SEQS):  # the mute-freqs files and mute-freq sums are written as in test/mute-freq-cap.py's write_parameter_dir(), on purpose (copied rather than shared, so each check script stands alone)
    utils.mkdir(pdir + '/mute-freqs')
    cols = ['position', 'mute_freq', 'lo_err', 'hi_err'] + [c for n in utils.nukes for c in (n, n+'_obs', n+'_lo_err', n+'_hi_err')]
    for gene in [TEMPLATE, OTHER]:
        with open('%s/mute-freqs/%s.csv' % (pdir, utils.sanitize_name(gene)), utils.csv_wmode()) as cfile:
            writer = csv.DictWriter(cfile, cols)
            writer.writeheader()
            for pos, gl_base in enumerate(seqs[gene]):
                obs = {n : (900 if n == gl_base else 30 + 10 * utils.nukes.index(n)) for n in utils.nukes}  # non-germline A 30, C 40, G 50, T 60
                tot = sum(obs.values())
                row = {'position' : pos, 'mute_freq' : 1 - obs[gl_base] / float(tot), 'lo_err' : 0., 'hi_err' : 0.}
                for n in utils.nukes:
                    row.update({n : obs[n] / float(tot), n+'_obs' : obs[n], n+'_lo_err' : 0., n+'_hi_err' : 0.})
                writer.writerow(row)
    for region, gcounts in [('v', gene_counts), ('d', {'IGHD1-1*01' : 300}), ('j', {'IGHJ4*02' : 300})]:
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
    def __init__(self, no_per_base_mutation=False):
        self.mutate_from_scratch = False
        self.no_per_base_mutation = no_per_base_mutation
        self.min_observations_per_gene = 20

# ----------------------------------------------------------------------------------------
def make_recombinator(pdir, workdir, glfo_seqs, no_per_base_mutation=False):  # just the attributes read_mute_freq_stuff() uses, so it doesn't need a whole simulation setup (<workdir> must be empty: Recombinator.__del__() removes it)
    reco = recombinator.Recombinator.__new__(recombinator.Recombinator)
    reco.args, reco.shm_parameter_dir, reco.workdir = FakeArgs(no_per_base_mutation=no_per_base_mutation), pdir, workdir
    reco.glfo = {'seqs' : {'v' : dict(glfo_seqs), 'd' : {}, 'j' : {}}}
    reco.all_mute_freqs, reco.all_mute_counts, reco.overall_gene_counts, reco.parameter_dir_glfos = {}, {}, None, {}
    return reco

# ----------------------------------------------------------------------------------------
def recombinator_checks(workdir):
    passed = []
    def new_reco(pdir, glfo_seqs, label, no_per_base_mutation=False):
        recodir = '%s/reco-%s' % (workdir, label)
        utils.mkdir(recodir)
        return make_recombinator(pdir, recodir, glfo_seqs, no_per_base_mutation=no_per_base_mutation)
    pdir = workdir + '/params'
    write_parameter_dir(pdir, {TEMPLATE : 100, OTHER : 200})  # OTHER has more counts, so count order alone would pick it
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        own_counts, _ = paramutils.read_mute_counts(pdir, OTHER, 'igh')
        template_counts, _ = paramutils.read_mute_counts(pdir, TEMPLATE, 'igh')
        reco = new_reco(pdir, SEQS, 'a')
        template = 'ACGTTGCAAGCTTACGGATCCAGT'
        deletion_dir = workdir + '/params-deletion'
        write_parameter_dir(deletion_dir, {TEMPLATE : 100}, dict(SEQS, **{TEMPLATE : template}))
        deleted = new_reco(deletion_dir, {TEMPLATE : template, NEW : template[:9] + template[10:]}, 'deleted')
        rates = deleted.get_mute_freqs(NEW)
        source_rates = paramutils.read_mute_freqs_with_weights(deletion_dir, [TEMPLATE])
        expected = [source_rates[i] for i in range(len(template)) if i != 9]
        reco_own = reco.get_mute_counts(OTHER)
        out_simgl = io.StringIO()
        with contextlib.redirect_stdout(out_simgl):
            reco_new = reco.get_mute_counts(NEW)
        own_freqs, template_freqs = reco.get_mute_freqs(OTHER), paramutils.read_mute_freqs_with_weights(pdir, [TEMPLATE])
        reco.get_mute_counts(TEMPLATE)
        emptysuffix_order = reco.order_per_base_extra_genes(TEMPLATE + '+', [OTHER, TEMPLATE])  # empty '+' suffix
        order = reco.order_per_base_extra_genes(NEW, [OTHER, TEMPLATE])
        hashed_order = reco.order_per_base_extra_genes(TEMPLATE + '+' + utils.uidhashstr('xyz'), [OTHER, TEMPLATE])
        malformed_order = reco.order_per_base_extra_genes(NEW + '+G2T', [OTHER, TEMPLATE])  # two '+'s, which split_inferred_allele_name() can't parse
        badhash_order = reco.order_per_base_extra_genes(TEMPLATE + '+zzz', [OTHER, TEMPLATE])  # '+' suffix that's neither mutation strings nor a hex hash
        tigger_order = reco.order_per_base_extra_genes(TEMPLATE + '_A1C', [OTHER, TEMPLATE])
        igdiscover_order = reco.order_per_base_extra_genes(TEMPLATE + '_S1098', [OTHER, TEMPLATE])
        reco_nopb = new_reco(pdir, dict(SEQS, **{TEMPLATE + '+C2A' : 'AAAGT'}), 'e', no_per_base_mutation=True)
        nopb_counts = reco_nopb.get_mute_counts(TEMPLATE + '+C2A')  # no file of its own, no template counts read
        dummy_counts, dummy_source = paramutils.read_mute_counts(pdir, glutils.dummy_d_genes['igk'], 'igk')
        reco_nogl = new_reco(pdir, {NEW : SEQS[NEW]}, 'b')  # source gene in neither germline set
        try:
            reco_nogl.get_mute_counts(NEW)
            nogl_raised = False
        except Exception as err:
            nogl_raised = 'no germline sequence for' in str(err)
        reco_pgl = new_reco(pdir, dict(SEQS, **{TEMPLATE : 'CACGT'}), 'f')  # simulation germline set disagrees with the parameter dir's about the template...
        reco_pgl.parameter_dir_glfos['igh'] = {'seqs' : {'v' : {TEMPLATE : SEQS[TEMPLATE]}, 'd' : {}, 'j' : {}}}  # ...which wins, since it's what the counts were computed against
        pgl_new = reco_pgl.get_mute_counts(NEW)
        try:
            paramutils.read_mute_counts(pdir, 'IGHV3-23*05', 'igh', extra_genes=['IGHV3-23*06'])
            raised = False
        except Exception as err:
            raised = 'no mute-freqs file' in str(err)
    passed.append(check('gene with its own counts: unchanged', reco_own == own_counts, ''))
    passed.append(check('deletion shifts borrowed rates', [rates[i] for i in range(len(expected))] == expected and len(expected) not in rates, str(rates)))
    passed.append(check('gene with enough counts of its own: mute freqs from only its own file', own_freqs == paramutils.read_mute_freqs_with_weights(pdir, [OTHER]) and reco.get_mute_freqs(TEMPLATE) == template_freqs, ''))
    passed.append(check('source gene only in the simulation germline set: that sequence, no warning', 'no germline sequence for' not in out_simgl.getvalue(), ''))
    passed.append(check('new allele name with an empty \'+\' suffix: count order, no crash', emptysuffix_order == [OTHER, TEMPLATE], str(emptysuffix_order)))
    passed.append(check('new allele: template first, although another allele has more counts', order == [TEMPLATE, OTHER], str(order)))
    passed.append(check('hashed new allele name: template first', hashed_order == [TEMPLATE, OTHER], str(hashed_order)))
    passed.append(check('malformed new allele name: count order, no crash', malformed_order == [OTHER, TEMPLATE], str(malformed_order)))
    passed.append(check('new allele name with a bad hash: count order, no crash', badhash_order == [OTHER, TEMPLATE], str(badhash_order)))
    passed.append(check('tigger name (_A1C): template first', tigger_order == [TEMPLATE, OTHER], str(tigger_order)))
    passed.append(check('igdiscover name (_S1098): template first', igdiscover_order == [TEMPLATE, OTHER], str(igdiscover_order)))
    passed.append(check('--no-per-base-mutation: no counts read, no raise', nopb_counts is None, str(nopb_counts)))
    passed.append(check('_ name with no sub version (J gene) parses to its template', glutils.get_template_gene('IGHJ5*02_c33t') == 'IGHJ5*02', glutils.get_template_gene('IGHJ5*02_c33t')))
    passed.append(check('light chain dummy d: empty counts, from itself', dummy_counts == {} and dummy_source == glutils.dummy_d_genes['igk'], '%s %s' % (dummy_counts, dummy_source)))
    passed.append(check('new allele: template\'s counts at positions where the bases agree', all(reco_new[p] == template_counts[p] for p in [0, 2, 3, 4]), ''))
    # position 1 (template A, new C): the template's 150 mutated observations there (C 40, G 50, T 60), divided by its fractions from C (position 2: A 30, G 50, T 60, of 140)
    passed.append(check('new allele: converted where they differ (position 1)', close(reco_new[1], {'A' : 150 * 30 / 140., 'C' : 900, 'G' : 150 * 50 / 140., 'T' : 150 * 60 / 140.}), str(reco_new[1])))
    passed.append(check('no germline sequence for the source gene: raises', nogl_raised, ''))
    passed.append(check('parameter dir germline set used over the simulation\'s', pgl_new == reco_new, ''))
    passed.append(check('no mute-freqs file for the gene or any extra gene: raises', raised, ''))
    pdir_few = workdir + '/params-few'
    write_parameter_dir(pdir_few, {TEMPLATE : 5, OTHER : 200})  # template below min_observations_per_gene
    with contextlib.redirect_stdout(io.StringIO()):
        reco_few = new_reco(pdir_few, SEQS, 'd')
        order_few = reco_few.order_per_base_extra_genes(NEW, [OTHER, TEMPLATE])
        order_missing = reco_few.order_per_base_extra_genes(NEW, [OTHER])
    passed.append(check('template with too few counts: count order', order_few == [OTHER, TEMPLATE], str(order_few)))
    pdir_min = workdir + '/params-min'
    write_parameter_dir(pdir_min, {TEMPLATE : FakeArgs().min_observations_per_gene, OTHER : 200})  # template at exactly min_observations_per_gene
    with contextlib.redirect_stdout(io.StringIO()):
        reco_min = new_reco(pdir_min, SEQS, 'j')
        order_min = reco_min.order_per_base_extra_genes(NEW, [OTHER, TEMPLATE])
    passed.append(check('template with exactly min_observations_per_gene counts: template first', order_min == [TEMPLATE, OTHER], str(order_min)))
    passed.append(check('template not among the replacement genes: not added', order_missing == [OTHER], str(order_missing)))
    aligned_pairs = []
    def recording_align(seq1, seq2):  # records the call, and returns the sequences unaligned (they're the same length here)
        aligned_pairs.append((seq1, seq2))
        return seq1, seq2
    real_align, utils.align_seqs = utils.align_seqs, recording_align
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            reco_nonallele = new_reco(pdir, dict(SEQS, **{'IGHV1-2*02' : 'ACCGT'}), 'h')  # no allele in the parameter dir, so it reads another gene's counts (same length)
            nonallele_counts = reco_nonallele.get_mute_counts('IGHV1-2*02')
            reco_allele = new_reco(pdir, SEQS, 'i')
            reco_allele.get_mute_counts(NEW)  # same length, and its source is an allele
    finally:
        utils.align_seqs = real_align
    passed.append(check('source gene not an allele: aligned although the same length; allele: not aligned', aligned_pairs == [('ACCGT', SEQS[OTHER])] and len(nonallele_counts) == len(SEQS[OTHER]), str(aligned_pairs)))
    pdir_tied = workdir + '/params-tied'
    tied_genes = ['IGHV3-23*0%d' % i for i in [1, 2, 3, 4, 5]]  # five, so that set order (which changes between runs) only matches name order by chance one time in 120
    write_parameter_dir(pdir_tied, {g : 100 for g in tied_genes})
    with contextlib.redirect_stdout(io.StringIO()):
        reco_tied = new_reco(pdir_tied, SEQS, 'g')
        tied_order = reco_tied.order_per_base_extra_genes('IGHV3-23*06', list(reversed(tied_genes)) + ['IGHV3-23*07'])  # not a new allele; IGHV3-23*07 isn't in the gene-probs files (0 counts)
    passed.append(check('count order: equal counts ordered by name, zero-count genes last', tied_order == tied_genes + ['IGHV3-23*07'], str(tied_order)))
    del deleted, reco, reco_nogl, reco_pgl, reco_few, reco_nopb, reco_tied, reco_nonallele, reco_allele, reco_min  # so Recombinator.__del__() removes their (empty) workdirs before the caller removes <workdir>
    return passed

# ----------------------------------------------------------------------------------------
if __name__ == '__main__':
    print('  convert_counts_at_differing_positions():')
    passed = conversion_checks()
    print('  align_counts_to_own_seq() and convert_counts_for_own_seq():')
    passed += alignment_checks()
    print('  get_mute_counts() and order_per_base_extra_genes() on a hand-built parameter dir:')
    workdir = tempfile.mkdtemp(prefix='convert-mute-counts-')
    try:
        passed += recombinator_checks(workdir)
    finally:
        shutil.rmtree(workdir)
    print('  %d/%d checks passed' % (sum(passed), len(passed)))
    sys.exit(0 if all(passed) else 1)
