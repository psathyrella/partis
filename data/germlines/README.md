## Updating a germline set (general recipe)

Use `merge-germline-set.py` to merge a freshly-downloaded set into an existing one. It's
always a union (we never drop a gene we already had). The two modes differ in which name
wins when both sets have the same sequence under different names:
  - augmentation: the new genes are from a *different* source (e.g. engelbrecht/rodriguez
    on top of imgt), so we keep our established (old) names.
  - replacement: the new set is a newer version of the *same* source (e.g. a fresh ogrdb
    pull), so it's authoritative -- its (new) names win, and any old genes missing from it
    get a warning (maybe real upstream removals, maybe a botched download). Note that
    "replacement" only sets this precedence: the missing genes are still *kept* (it's a
    union either way), so actually removing them is a separate, manual decision.
  # augmentation (new genes from a different source), new set already in partis layout:
  ./data/germlines/merge-germline-set.py --species human --new-dir <partis-layout-dir> --expected augmentation --write
  # replacement (newer version of the same source):
  ./data/germlines/merge-germline-set.py --species macaque --new-dir data/germlines/ogrdb-download/macaque --expected replacement --write

`--new-dir` must be in partis layout (`<dir>/<locus>/<locus>{v,d,j}.fasta` [+ extras.csv]).
For an ogrdb download that is a single combined fasta, first split it per region/locus
(see the ogrdb download + split notes below). Codon positions for new genes are inferred
by aligning to the old set, so an extras.csv in the new set is optional; add
`--sanitize-names` only if the new set's fasta ids aren't already valid gene names.
Default is a dry run; add `--write` to write the merged set. It prints the added and
old-only gene names plus the conflicts (redirect stdout to a file for a record -- see the
per-species changelog/ dirs). Review the output and every warning before committing.
New genes whose conserved codon can't be used (the sequence ends before it, or a v cysteine
is out of frame) are left out of the merge and listed.

After every merge, rewrite the functionality file and then remove non-functional genes
(logging each to changelog/ as above):
  ./data/germlines/write-functionalities.py --species <species> --write
  ./data/germlines/remove-nonfunctional-genes.py --species <species> --write
  ./data/germlines/write-functionalities.py --species <species> --write

## Functionality and unusable genes (issue #421)

`<species>/functionalities.csv` gives every gene's functionality (F, ORF, P, or blank if
unknown), with where it came from and the sequence it applies to. It's written by
`write-functionalities.py`, which labels by sequence only (never by name): exact match to
the IMGT GENE-DB download in `imgt-download/genedb/` (`get-genedb.sh`; all F, ORF and P
entries), then for macaque exact match to OGRDB's `functional` field
(`ogrdb-download/macaque/get-functional.py`), then the nearest IMGT entry within 8 nt.
Whatever the source, a V or J gene with an in-frame stop that no deletion removes (a V
stop before the cysteine, or a J stop at or after the conserved codon) is labeled P (issue #485).
partis uses it to keep non-F genes out of from-scratch simulation; annotation doesn't use it.
NOTE `imgt-download/human/` is a different, smaller IMGT download (F+ORF+in-frame P).

`remove-unusable-genes.py` removes genes whose conserved codon can't be used (see its
docstring); it was run on human and macaque in 2026-10 (see changelog/).

The default human and macaque sets contain only functional (F) genes: `remove-nonfunctional-genes.py`
removes ORF, P, and unknown-functionality genes (reasons in its docstring and in
https://github.com/psathyrella/partis/issues/421#issuecomment-6007296922). To use non-functional
genes, pass your own set with `--initial-germline-dir`.

---

human: download from https://ogrdb.airr-community.org/germline_sets/Human
  - use the "AIRR-seq reference set" (not the "source set" -- this has duplicates, among other things)
  - make a dir, separate v/d/j files
  - run (separately for each locus): ./bin/partis cache-parameters --locus igh --infname test/mishmash.fa --n-max-queries 1 --sanitize-input-germlines --initial-germline-dir <ogrdb-dir>
    - input file doesn't matter/isn't used
    - add something like: `glutils.write_glfo('ogrdb-ref/ogrdb-sanitized', glfo, debug=True)` to `bin/partis` where `args.sanitize_input_germlines` gets used
  - also added genes from genomic sequencing in engelbrecht/rodriguez papers, downloaded from vdjbase
    (2026, issue #396): the vdjbase download is in vdjbase-download/human/, where
    split-germlines.py and process-germlines.py combine it with imgt-download/human/ (see
    process-germlines.py for how to rerun it). That set was built for annotating one cohort,
    so it kept imgt ORFs and genes with unusable conserved codons; the latter were removed in
    2026-10 (issue #421).

macaque/ is merged from imgt, ramesh, and ogrdb (the bulk of it is now ogrdb)
  - ogrdb https://ogrdb.airr-community.org/germline_sets/Macaca%20mulatta
  - sets G00091 (IGH), G00092 (IGK), G00093 (IGL); pulled via the api, e.g.
    curl https://ogrdb.airr-community.org/api/germline/set/G00091/published/ungapped
  - staged (split per region) in ogrdb-download/macaque/, merged in with
    merge-germline-set.py --species macaque --expected replacement (issue #396)
  - note that this was a union merge (as always), so while ogrdb names/seqs won on
    conflicts, 217 genes from the previous imgt+ramesh set that aren't in ogrdb were
    kept (38 ighv, 23 ighd, 91 igkv, 64 iglv, 1 iglj). They're flagged as "old-only" in
    changelog/2026-07-30-ogrdb-macaque-update.log; nobody has yet checked whether these
    are real upstream removals (in which case we'd want to drop them) or just genes
    ogrdb hasn't included.
  - in 2026-10 16 macaque v genes with an out-of-frame cysteine were removed (issue #421,
    changelog/2026-10-05-remove-unusable-genes.log), including the 9 IGLV0-D2KF/JFFW alleles,
    which have a 4-nt FR3 deletion (ogrdb calls them functional).

mouse/ is merged from imgt, ogrdb c57bl, and ogrdb balbc

c57bl/ and balbc/ are just from ogrdb

to update mouse germlines, download from: https://ogrdb.airr-community.org/germline_sets/Mouse
  1) cp unaligned fastas to appropriate dir in ogrdb-downloads/
  2) split apart igh files, cp igk/igl files from germlines/mouse/
  3) merge in with merge-germline-set.py (see "Updating a germline set" above), once per mouse type
  4) after checking that everything went well, replace old mouse/ dirs with new merged dirs

leader and constant genes from imgt, with extra c genes from the flairr-seq authors
  - Any allele with a name of <gene>_FL_<number> or <gene>*N<number> is novel and not found in the IMGT database.
  - Any allele with the name <gene>-FL or *<number>_ext<number> is an extension of a documented IMGT allele. Some alleles with the first syntax have a letter signifying it is an extension of an IMGT allele but contains unique sequence from other extensions of that allele. 
  - i.e. there's tons of duplicate stuff in here and i'm not sorting through it, whatever
