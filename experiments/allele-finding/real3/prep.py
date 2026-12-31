# More real samples for allele finding: writes /fh/fast/.../real3/<study>/<sample>/reads.fa (reads renamed r<N>, since partis can't take ':' or '|' in
# names) and names.tsv (new name, original header). Studies (READMEs in /fh/fast/matsen_e/data/<name>/README.md):
#   rodriguez-race   Rodriguez 2023 IgG 5' RACE (UMI consensus, full length with leader), 50 people
#   rodriguez-primer Rodriguez 2023 IgG IGHV FR-primer libraries (reads start inside V), 104 people; the same cohort has genomic IGH assemblies
#   ford-igg, ford-igm  Ford 2023 FLAIRR-seq (UMI consensus with >= 2 reads, 5' UTR to CH3), 10 people each; reads cut to their first 900 bases
#   soto             Soto 2019, the full-length filtered reads of each of 3 donors, a random 100,000 (seed 1)
#   anton            Anton HSV bulk heavy chain (Takara SMART-BCR, 5' UTR on), processed/v10 <subject>-bulk-merged-100k-igh, split by cell type: 100,000 each of
#                    naive, memory (mbc) and antibody-secreting (asc) for cf, kh, sa; 100,000 'total' for aw
#   anton            Anton HSV bulk heavy chain (Takara SMART-BCR, 5' UTR on), processed/v10 <subject>-bulk-merged-100k-igh, split by cell type: 100,000 each of
#                    naive, memory (mbc) and antibody-secreting (asc) for cf, kh, sa; 100,000 'total' for aw
# prep.py
import os, glob, random
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/real3'
D = '/fh/fast/matsen_e/data'
def fasta(fn):
    name, seq = None, []
    for line in open(fn):
        line = line.strip()
        if line.startswith('>'):
            if name is not None: yield name, ''.join(seq)
            name, seq = line[1:], []
        elif line: seq.append(line)
    if name is not None: yield name, ''.join(seq)
def write(study, sample, reads, ncut=None):
    od = '%s/%s/%s' % (B, study, sample); os.makedirs(od, exist_ok=True)
    if os.path.exists(od + '/reads.fa'): return
    with open(od + '/reads.fa.tmp', 'w') as f, open(od + '/names.tsv', 'w') as g:
        for i, (n, s) in enumerate(reads):
            f.write('>r%d\n%s\n' % (i, s[:ncut] if ncut else s)); g.write('r%d\t%s\n' % (i, n))
    os.replace(od + '/reads.fa.tmp', od + '/reads.fa')
    print(study, sample, i + 1)
for kind, study in [('race', 'rodriguez-race'), ('primer', 'rodriguez-primer')]:
    for fn in sorted(glob.glob('%s/rodriguez-airr-seq/get_changeos/G/%s_airr_samples/*/*.fasta' % (D, kind))):
        write(study, os.path.basename(os.path.dirname(fn)), fasta(fn))
for iso in ['IgG', 'IgM']:
    for fn in sorted(glob.glob('%s/ford-flairr-seq/data/%sFLAIRR_%s_*-C_atleast-2.fasta' % (D, '' if iso == 'IgG' else 'IGHM/', iso))):
        write('ford-' + iso.lower(), os.path.basename(fn).split('_')[2], fasta(fn), ncut=900)
for donor in ['Donor01', 'Donor02', 'Donor03']:
    fn = '/fh/fast/matsen_e/processed-data/partis/soto-bcr-bench/soto-refilter-5566ef9d1/%s/refilter/%s_fullvdj_v1_strict.fasta' % (donor, donor)
    if os.path.exists('%s/soto/%s/reads.fa' % (B, donor)): continue
    rng = random.Random(1); keep = []
    for i, r in enumerate(fasta(fn)):  # reservoir sample of 100,000
        if i < 100000: keep.append(r)
        else:
            j = rng.randint(0, i)
            if j < 100000: keep[j] = r
    write('soto', donor, keep)
import json, collections
A = '/fh/fast/matsen_e/data/anton-hsv/processed/v10'
for subj in ['aw', 'cf', 'kh', 'sa']:
    meta = json.load(open('%s/%s-bulk-merged-100k-igh/meta.yaml' % (A, subj)))
    by = collections.defaultdict(list)
    for n, s in fasta('%s/%s-bulk-merged-100k-igh/seqs.fa' % (A, subj)): by[meta[n]['cell-type']].append((n, s))
    for ct, reads in sorted(by.items()): write('anton', '%s-%s' % (subj, ct), reads)
import json, collections
A = '/fh/fast/matsen_e/data/anton-hsv/processed/v10'
for subj in ['aw', 'cf', 'kh', 'sa']:
    meta = json.load(open('%s/%s-bulk-merged-100k-igh/meta.yaml' % (A, subj)))
    by = collections.defaultdict(list)
    for n, s in fasta('%s/%s-bulk-merged-100k-igh/seqs.fa' % (A, subj)): by[meta[n]['cell-type']].append((n, s))
    for ct, reads in sorted(by.items()): write('anton', '%s-%s' % (subj, ct), reads)
