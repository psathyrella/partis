#!/bin/bash
# P17: make afrec-s.json (the recorder with every read's span, 'spans', and its collapse groups, 'groups_span'; allelefinder.py md5 fedd975f, saved in
# p17/allelefinder-spans.py) on an NFS host, next to each sample's existing afrec files, with the same command as the sample's existing recording.
#   p17job.sh wr <rep-*-vsearch-rec* dir>        whole repertoire (#500 removal, ~/work/partis-ratio), as q/job.sh vsearchrec
#   p17job.sh af1 <run dir> <out dir>             af1 (main's removal, ~/work/partis-af), the harness's own command, as af/replay.sh
#   p17job.sh fasta <file> <out dir> <seed> [partis options]   a real sample (e.g. Briney's csv: --name-column seq_id --seq-column vdj_nt --n-max-queries 100000),
#                                                 or simulated reads with 5' ends cut; #500 removal, as real2/record_fa.sh and record.sh
set -u
B=/fh/fast/matsen_e/dralph/partis-germline-inference
source $HOME/work/loris-experiments/exploris/.venv/bin/activate
export TERM=xterm LD_LIBRARY_PATH=/app/software/Mamba/23.11.0-0/lib PARTIS_AF_COLLAPSE=vsearch
NP=16
kind=$1
if [ $kind = wr ]; then
    O=$2
    [ -f $O/afrec-s.json ] && exit 0
    if [[ $O == $B/rep-clonal* ]]; then R=$B/runs/clonal/${O#$B/rep-clonal*/*/}
    elif [[ $O == $B/rep-e2e* ]]; then R=$B/runs/e2e/ratio/${O#$B/rep-e2e*/*/}
    else R=$B/runs/base10/${O#$B/rep-base10*/*/}; fi
    nmax=$(echo $O | grep -o -- '-vsearch-rec-n[0-9]*' | grep -o '[0-9]*$'); nq=""; [ -n "$nmax" ] && nq="--n-random-queries $nmax"
    WT=$HOME/work/partis-ratio; cd $WT; export PYTHONPATH=$WT
    PARTIS_AF_RECORD=$O/afrec-s.json.tmp python bin/partis cache-parameters --infname $R/simu.yaml --only-smith-waterman --initial-germline-dir data/germlines/human --allele-removal-outdir $O/allele-removal-s --debug-allele-finding --is-simu --simulation-germline-dir $R/germlines/simulation --n-procs $NP --parameter-dir $O/partis-s --random-seed ${R##*seed-} $nq > $O/record-s.log 2>&1
    e=$?
elif [ $kind = af1 ]; then
    R=$2; O=$3; mkdir -p $O
    [ -f $O/afrec-s.json ] && exit 0
    WT=$HOME/work/partis-af; cd $WT; export PYTHONPATH=$WT
    cmd=$(grep -a 'partis cache-parameters' $R/run.log | grep -a -- '--only-smith-waterman' | head -1 | sed 's/\x1b\[[0-9;]*m//g; s/^run //')
    [ -z "$cmd" ] && { echo "af1 $R no cmd"; exit 1; }
    cmd=$(echo "$cmd" | sed "s|[^ ]*/bin/partis|$WT/bin/partis|; s|--parameter-dir [^ ]*|--parameter-dir $O/partis-s|; s|--allele-removal-outdir [^ ]*|--allele-removal-outdir $O/allele-removal|; s|--n-procs [0-9]*|--n-procs $NP|")
    echo "$cmd" > $O/cmd.txt
    PARTIS_AF_RECORD=$O/afrec-s.json.tmp $cmd > $O/record-s.log 2>&1
    e=$?
elif [ $kind = fasta ]; then
    F=$2; O=$3; seed=$4; shift 4; extra="$*"; mkdir -p $O
    [ -f $O/afrec-s.json ] && exit 0
    WT=$HOME/work/partis-ratio; cd $WT; export PYTHONPATH=$WT
    PARTIS_AF_RECORD=$O/afrec-s.json.tmp python bin/partis cache-parameters --infname $F $extra --locus igh --only-smith-waterman --initial-germline-dir data/germlines/human --allele-removal-outdir $O/allele-removal-s --debug-allele-finding --n-procs $NP --parameter-dir $O/partis-s --random-seed $seed > $O/record-s.log 2>&1
    e=$?
fi
[ $e = 0 ] && [ -f $O/afrec-s.json.tmp ] && mv $O/afrec-s.json.tmp $O/afrec-s.json
rm -f $O/partis-s/sw-cache-*.yaml
echo "$kind $O exit $e $(hostname) $(date +%H:%M)"
