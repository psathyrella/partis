# the new-allele search with the current settings on one run dir, to a scratch output: $1 dir, $2 out, rest extra options
source ~/work/partis/.venv/bin/activate; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; cd /tmp/dralph/alrm/af
O=$1; OUT=$2; shift 2
python levelfree-frozen8.py --smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins --consensus-extend "$@" --outfname $OUT > /dev/null 2>&1
echo HW-DONE $?
