#!/bin/bash
# Tang 2020 (tang-deepshm), the 14 non-CLL donors, naive and celltype-pass (MZ/MEM/PC) files: fasta (<= 100k random reads), record, then the prototype
cd /tmp/dralph/alrm/af/real2
D=/fh/fast/matsen_e/data/tang-deepshm/from_our_db/post_mod; R=/fh/fast/matsen_e/dralph/partis-germline-inference/real2/tang
mkdir -p $R/fa
for d in AG391 AG445 AG476 B10 B11 B12 B13 B14 B16 B17 B18 B19 B20 B21; do for c in naive pass; do
  [ -f $R/fa/$d-$c.fa ] || python3 tang_fa.py $D/${d}_ourDB_mod_db-pass_clone-pass_celltype-$c.tsv $R/fa/$d-$c.fa
done; done
for d in AG391 AG445 AG476 B10 B11 B12 B13 B14 B16 B17 B18 B19 B20 B21; do for c in naive pass; do echo "$R/fa/$d-$c.fa $R/$d-$c"; done; done | xargs -P 4 -L 1 bash record_fa.sh
for d in AG391 AG445 AG476 B10 B11 B12 B13 B14 B16 B17 B18 B19 B20 B21; do for c in naive pass; do echo $R/$d-$c; done; done | xargs -P 6 -I{} bash find.sh {}
echo TANG-DONE
