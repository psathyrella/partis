from __future__ import absolute_import, division, unicode_literals
from __future__ import print_function
import os
import csv
import operator
import sys

from . import glutils
from . import utils
from io import open

# ----------------------------------------------------------------------------------------
def simplify_state_name(state_name):
    if state_name.find('IG') == 0 or state_name.find('TR') == 0:
        return state_name[state_name.rfind('_') + 1 : ]
    elif state_name == 'insert_left':
        return 'i_l'
    elif state_name == 'insert_right':
        return 'i_r'
    else:
        return state_name

# ----------------------------------------------------------------------------------------
# returns (counts, source_gene), where <source_gene> is the gene whose file the counts came from (<gene> unless <extra_genes> are needed)
def read_mute_counts(indir, gene, locus, extra_genes=None, debug=False):  # NOTE I'm adding the <extra_genes> arg in a hackish way because i need this to not crash in one specific instance (running bin/test-germline-inference.py) where the file for <gene> doesn't exist, but I don't remember/understand how this fcn and the following function work well enough to do this more sensibly
    # NOTE also that this new hack that allows a different gene's counts to be used might break something later on if the genes have different lengths? I have no idea
    # UPDATE simulation now aligns the two germline sequences and maps the counts onto the gene's own positions (see convert_counts_for_own_seq())
    # ----------------------------------------------------------------------------------------
    def read_single_file(gtmp):
        mfname = indir + '/mute-freqs/' + utils.sanitize_name(gtmp) + '.csv'
        if not os.path.exists(mfname):
            return None
        observed_counts = {}
        with open(mfname, 'r') as mutefile:
            reader = csv.DictReader(mutefile)
            for line in reader:
                pos = int(line['position'])
                assert pos not in observed_counts
                observed_counts[pos] = {n : int(line[n + '_obs']) for n in utils.nukes}
        if debug:
            print('    read %d per-base mute counts from %s' % (len(observed_counts), mfname))
        return observed_counts

    # ----------------------------------------------------------------------------------------
    if extra_genes is not None:  # I don't want to fix it cause it'd be kinda hard, and also I don't think it ever happens under normal circumstances -- it's only called with this arg from simulation, in which case you should always have parameters for the gene you're asking for
        print('%s Reading per-base mutation counts for genes (%s) in addition to the desired one (%s), since it has none of its own. At positions where the genes\' germline bases differ, simulation converts them (paramutils.convert_counts_for_own_seq()), but they\'re still another gene\'s counts.' % (utils.color('red', 'warning'), utils.color_genes(extra_genes), utils.color_gene(gene)))
        print('   This should only happen if you\'re doing something weird, probably running simulation asking for genes for which you don\'t have parameters (e.g. new alleles).')
        print('   If this is the case and you only care that it doesn\'t crash, and not that the mutation model is particularly accurate, this is fine.')
    if gene == glutils.dummy_d_genes[locus]:
        return {}, gene

    if extra_genes is None:
        approved_genes = [gene]
    else:
        assert gene not in extra_genes
        approved_genes = [gene] + extra_genes

    observed_counts, source_gene = None, None
    for gtmp in approved_genes:
        observed_counts = read_single_file(gtmp)
        if observed_counts is not None:  # HACK this just uses the first one that's there (in the vast majority of cases it'll just be <gene> -- i think the only way it can be missing is if you hard code a specific gene (e.g. in bin/test-germline-inference.py) and it isn't in the parameter directory you passed
            source_gene = gtmp
            break
    if observed_counts is None:
        raise Exception('no mute-freqs file in %s for any of %s' % (indir, ' '.join(approved_genes)))
    return observed_counts, source_gene  # raw per-{ACGT} counts for each position, summed over genes ("raw" as in not a weighted average over a bunch of genes as in read_mute_freqs_with_weights())

# ----------------------------------------------------------------------------------------
# converting another gene's per-base counts for a gene that has none of its own (see convert_counts_at_differing_positions())
min_substitution_counts = 10  # below this many observed substitutions from a base, its mutations are spread evenly over the three targets (with fewer, each single count moves a target's fraction by more than 0.1, so the measured fractions are mostly noise)

# ----------------------------------------------------------------------------------------
def get_substitution_counts(counts, germline_seq):  # return a table [from base][to base] of how many times the gene's germline base was observed mutated to each other base, summed over all positions (at each position with an ACGT germline base, every count of a different base is a substitution from it)
    substitution_counts = {n : {t : 0 for t in utils.nukes} for n in utils.nukes}
    for pos, pcounts in counts.items():
        germline_base = germline_seq[pos] if pos < len(germline_seq) else None
        if germline_base not in utils.nukes:
            continue
        for target in utils.nukes:
            if target != germline_base:
                substitution_counts[germline_base][target] += pcounts[target]
    return substitution_counts

# ----------------------------------------------------------------------------------------
def get_target_fractions(substitution_counts, from_base):  # fraction of substitutions from <from_base> going to each base (0 for <from_base> itself), uniform over the other three if there are fewer than <min_substitution_counts>
    n_total = sum(substitution_counts[from_base].values())  # the <from_base> entry is always 0
    if n_total < min_substitution_counts:
        return {t : 0. if t == from_base else 1. / 3 for t in utils.nukes}
    return {t : substitution_counts[from_base][t] / float(n_total) for t in utils.nukes}

# ----------------------------------------------------------------------------------------
def convert_counts_at_differing_positions(counts, source_seq, own_seq, substitution_counts=None):
    # Return a copy of <counts> in which the counts at each position where <source_seq> and <own_seq> have different germline bases are replaced by an estimate of where mutations from <own_seq>'s base go.
    # <counts> are per-base counts observed on <source_seq>'s gene, which we use for the gene with germline <own_seq> because it has none of its own (e.g. a new allele, using its template's counts).
    # <counts>, <source_seq> and <own_seq> must be indexed by the same positions (see align_counts_to_own_seq()).
    # Why: at a differing position, the source base's count is mostly the source gene's unmutated reads, not mutations to that base, so if we left it, nearly every simulated mutation there would go to the source base.
    # How: the new counts are the position's mutated observations (all its counts except the source base's), divided among the three bases other than the own base in the proportions in which the source gene's
    # mutations from the own base go to them, pooled over the whole gene (<substitution_counts>, see get_substitution_counts() and get_target_fractions()).
    # Details:
    #  - the mutated observations include the own base's count (which can include reads from an allele with that base). Their total only matters relative to the pseudocounts, min_fraction and shm_target_spread
    #    in recombinator get_pbfreqs(), since get_pbfreqs() uses only the targets' ratios.
    #  - the own base's entry is set to the source base's count, but its value doesn't matter, since get_pbfreqs() zeroes the naive base.
    #  - positions where either base isn't ACGT, or that are past the end of either sequence, are left unchanged.
    #  - <substitution_counts> defaults to get_substitution_counts(<counts>, <source_seq>).
    if substitution_counts is None:
        substitution_counts = get_substitution_counts(counts, source_seq)
    new_counts = {}
    for pos, pcounts in counts.items():
        source_base = source_seq[pos] if pos < len(source_seq) else None
        own_base = own_seq[pos] if pos < len(own_seq) else None
        if source_base not in utils.nukes or own_base not in utils.nukes or source_base == own_base:
            new_counts[pos] = pcounts
            continue
        n_mutated = sum(pcounts[n] for n in utils.nukes if n != source_base)
        fractions = get_target_fractions(substitution_counts, own_base)
        new_counts[pos] = {t : pcounts[source_base] if t == own_base else n_mutated * fractions[t] for t in utils.nukes}
    return new_counts

# ----------------------------------------------------------------------------------------
def align_counts_to_own_seq(counts, source_seq, own_seq, substitution_counts, align_same_length=False):
    # Return <counts> re-indexed from <source_seq>'s positions to <own_seq>'s, and the source germline base at each of <own_seq>'s positions (N where <source_seq> has no base there), for passing to
    # convert_counts_at_differing_positions().
    # If the two sequences have the same length and <align_same_length> isn't set, positions are taken to line up, and <counts> and <source_seq> are returned unchanged. For alleles of one gene that's nearly
    # always right, and it saves running mafft (it misses two indels that offset each other): e.g. mafft puts no gaps in any of the 1871 pairs of same-length alleles in partis's human igh v germline set.
    # Otherwise the two sequences are aligned with mafft, and positions are mapped through the alignment, so an indel between them (e.g. in an indel'd new allele) doesn't shift every later position:
    #  - a position present in both sequences gets the counts of the source position it's aligned to
    #  - a position present only in <own_seq> has no observed counts, so it gets the source gene's pooled fractions from its own base (see get_target_fractions()), times the source gene's mean number of mutated observations per position
    #  - a position present only in <source_seq> is dropped
    if len(source_seq) == len(own_seq) and not align_same_length:
        return counts, source_seq
    mutated_per_pos = [sum(pcounts[n] for n in utils.nukes if n != source_seq[pos]) for pos, pcounts in counts.items() if pos < len(source_seq) and source_seq[pos] in utils.nukes]
    mean_n_mutated = sum(mutated_per_pos) / float(len(mutated_per_pos)) if len(mutated_per_pos) > 0 else 0.
    own_aligned, source_aligned = utils.align_seqs(own_seq, source_seq)
    new_counts, mapped_source_bases = {}, []
    iown, isource = 0, 0
    for own_char, source_char in zip(own_aligned, source_aligned):
        own_gap, source_gap = own_char in utils.gap_chars, source_char in utils.gap_chars
        if own_gap and source_gap:
            continue
        if own_gap:  # a source base that <own_seq> lacks
            isource += 1
            continue
        if source_gap:  # an own base that <source_seq> lacks
            if own_seq[iown] in utils.nukes:
                fractions = get_target_fractions(substitution_counts, own_seq[iown])
                new_counts[iown] = {t : mean_n_mutated * fractions[t] for t in utils.nukes}
            mapped_source_bases.append(utils.ambig_base)
            iown += 1
            continue
        if isource in counts:
            new_counts[iown] = counts[isource]
        mapped_source_bases.append(source_seq[isource])
        iown += 1
        isource += 1
    if iown != len(own_seq) or isource != len(source_seq):
        raise Exception('alignment of %s and %s has %d and %d bases (expected %d and %d)' % (own_seq, source_seq, iown, isource, len(own_seq), len(source_seq)))
    return new_counts, ''.join(mapped_source_bases)

# ----------------------------------------------------------------------------------------
def convert_counts_for_own_seq(counts, source_seq, own_seq, align_same_length=False):  # per-base counts from <source_seq>'s gene, for a gene with germline <own_seq> that has none of its own: aligned to <own_seq>'s positions, then converted where the germline bases differ
    substitution_counts = get_substitution_counts(counts, source_seq)
    aligned_counts, mapped_source_seq = align_counts_to_own_seq(counts, source_seq, own_seq, substitution_counts, align_same_length=align_same_length)
    return convert_counts_at_differing_positions(aligned_counts, mapped_source_seq, own_seq, substitution_counts=substitution_counts)

# ----------------------------------------------------------------------------------------
def read_mute_freqs_with_weights(indir, approved_genes, overall_mute_freq=None, debug=False):  # it would be nice to eventually align the genes before combining
    # returns:
    #  - mute_freqs: inverse error-weighted average mute freq over all genes for each position
    #     - also includes weighted and unweigthed means over positions
    # <overall_mute_freq>: sample mean for the zero-count cap (from <indir> if None)

    if len(approved_genes) == 0:
        raise Exception('no approved genes')

    if approved_genes[0] == glutils.dummy_d_genes[utils.get_locus(approved_genes[0])]:
        return {'overall_mean' : 0.5, 'unweighted_overall_mean' : 0.5}

    if debug:
        print('    reading mute freqs from %s for %d gene%s: %s' % (indir, len(approved_genes), utils.plural(len(approved_genes)), utils.color_genes(approved_genes)))

    # cap for the zero-count substitution below (see the comment there)
    if overall_mute_freq is None:
        overall_mute_freq = utils.get_mean_mfreq(indir)

    # add an observation for each position, for each gene where we observed that position NOTE this would be more sensible if they were aligned first
    observed_freqs = {}
    for gene in approved_genes:
        mutefname = indir + '/mute-freqs/' + utils.sanitize_name(gene) + '.csv'
        if not os.path.exists(mutefname):
            continue
        with open(mutefname, 'r') as mutefile:
            reader = csv.DictReader(mutefile)
            for line in reader:
                pos = int(line['position'])
                freq = float(line['mute_freq'])
                lo_err = float(line['lo_err'])  # NOTE lo_err in the file is really the lower *bound*
                hi_err = float(line['hi_err'])  #   same deal
                assert freq >= 0.0 and lo_err >= 0.0 and hi_err >= 0.0  # you just can't be too careful

                if freq < utils.eps or abs(1.0 - freq) < utils.eps:  # if <freq> too close to 0 or 1, replace it with the midpoint of its uncertainty band
                    # ...but never above the sample's overall mutation frequency: at zero observed
                    # mutations lo_err is 0, so the midpoint is half the upper confidence bound, which
                    # goes as ~1.2/n. On near-unmutated (naive) data the measured freq is zero at
                    # essentially every position, so without this cap a gene's mute freqs -- and hence
                    # its per_gene_mute_freq -- are set by how many sequences were annotated rather than
                    # by the sequences. Measured on human igk: a rare allele lands at 2-3.5x the lower
                    # bound (then 0.01) in a 50k sample and exactly 1.0x in a 1.02M one, and the hmm then
                    # treats an exact match to that allele as unlikely and hands its sequences to a
                    # common sibling, each picking up one spurious mutation where the two differ.
                    # A position with zero observed mutations should not be modelled as mutating more
                    # often than the average position in the same sample.
                    freq = min(0.5 * (lo_err + hi_err), overall_mute_freq)

                if pos not in observed_freqs:
                    observed_freqs[pos] = []

                observed_freqs[pos].append({'freq' : freq, 'err' : max(abs(freq-lo_err), abs(freq-hi_err))})  # append one for each gene

    # set final mute_freqs[pos] to the (inverse error-weighted) average over all the observations [i.e. genes] for each position
    mute_freqs = {}
    for pos in observed_freqs:
        total, sum_of_weights = 0.0, 0.0
        for obs in observed_freqs[pos]:  # loop over genes
            assert obs['err'] > 0.0
            weight = 1.0 / obs['err']
            total += weight * obs['freq']
            sum_of_weights += weight
        assert sum_of_weights > 0.0
        mean_freq = total / sum_of_weights
        mute_freqs[pos] = mean_freq

    # NOTE I'm sure that this weighting scheme makes sense for comparing differeing genes at the same position, but I'm less sure it makes sense for the overall mean. But, I don't want to track down all the places that changing it might affect right now
    mute_freqs['overall_mean'] = 0.
    weighted_denom = sum([1. / obs['err'] for pos in observed_freqs for obs in observed_freqs[pos]])
    if weighted_denom > 0.:
        mute_freqs['overall_mean'] = sum([obs['freq'] / obs['err'] for pos in observed_freqs for obs in observed_freqs[pos]]) / weighted_denom

    # I need the inverse-error-weighted numbers to sensibly combine genes, but then I also need unweigthed values that I can easily write to the yaml files for other people to use
    mute_freqs['unweighted_overall_mean'] = 0.
    unweighted_denom = sum([len(observed_freqs[pos]) for pos in observed_freqs])
    if unweighted_denom > 0.:
        mute_freqs['unweighted_overall_mean'] = sum([obs['freq'] for pos in observed_freqs for obs in observed_freqs[pos]]) / unweighted_denom

    if debug:
        iskipstart = 35  # i.e. for v genes skip the middle positions
        positions = sorted(observed_freqs)
        if len(positions) > 2 * iskipstart:
            print('      %s%s%s' % (' '.join([('%4d' % p) for p in positions[:iskipstart]]), utils.color('blue', ' [...] '), ' '.join([('%4d' % p) for p in positions[len(positions) - iskipstart :]])))
            print('      %s%s%s' % (' '.join([('%4.2f' % mute_freqs[p]) for p in positions[:iskipstart]]), utils.color('blue', ' [...] '), ' '.join([('%4.2f' % mute_freqs[p]) for p in positions[len(positions) - iskipstart :]])))
        else:
            print('      %s' % ' '.join([('%4d' % p) for p in positions]))
            print('      %s' % ' '.join([('%4.2f' % mute_freqs[p]) for p in positions]))
        print('        overall mean: %5.3f (unweighted %5.3f)' % (mute_freqs['overall_mean'], mute_freqs['unweighted_overall_mean']))

    return mute_freqs

# ----------------------------------------------------------------------------------------
def make_mutefreq_plot(plotdir, gene_name, positions, debug=False):
    from . import plotting
    """ NOTE shares a lot with make_transition_plot() in bin/plot-hmms.py. """
    nuke_colors = {'A' : 'red', 'C' : 'blue', 'G' : 'orange', 'T' : 'green'}
    fig, ax = plotting.mpl_init()
    fig.set_size_inches(plotting.plot_ratios[utils.get_region(gene_name)])

    ibin = 0
    if debug:
        print('  %s' % utils.color_gene(utils.unsanitize_name(gene_name)))
    legend_colors = set()
    for info in positions:
        posname = info['name']

        # make label below bin for position and germline nuke
        ax.text(-0.5 + ibin, -0.075, simplify_state_name(posname), rotation='vertical', size=8)
        ax.text(-0.5 + ibin, -0.15, info.get('gl_nuke', '?'), fontsize=10, fontweight='bold')
        sorted_nukes, _ = zip(*sorted(list(info['nuke_freqs'].items()), key=operator.itemgetter(1), reverse=True))
        if 'gl_nuke' in info and info['gl_nuke'] in info['nuke_freqs']:  # put the germline nuke first if we have it (second clause is for states with germline N))
            sorted_nukes = [info['gl_nuke']] + [n for n in sorted_nukes if n != info['gl_nuke']]

        total = 0.0
        alpha = 0.6
        for nuke in sorted_nukes:
            prob = info['nuke_freqs'][nuke]
            color = nuke_colors[nuke]

            label_to_use = None
            if color not in legend_colors:
                label_to_use = nuke
                legend_colors.add(color)

            # horizontal line at height total+prob
            ax.plot([-0.5 + ibin, 0.5 + ibin], [total + prob, total + prob], color=color, alpha=alpha, linewidth=3, label=label_to_use)

            # vertical line from total to total + prob
            ax.plot([ibin, ibin], [total + 0.01, total + prob], color=color, alpha=alpha, linewidth=3)

            # # write [ACGT] at midpoint between total and total+prob
            # midpoint = 0.5*(prob + 2*total)
            # ... *redacted*

            total += prob

        ibin += 1

    ax.get_xaxis().set_visible(False)
    plotting.mpl_finish(ax, plotdir, gene_name, ybounds=(-0.01, 1.01), xbounds=(-3, len(positions) + 3), leg_loc=(0.95, 0.1), adjust={'left' : 0.1, 'right' : 0.8}, leg_prop={'size' : 8})
