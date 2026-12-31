# after the xargs bug in run_record_wr.sh: remove the misnamed rep-base10-vsearch-rec-n dir, and any recording dir whose afrec-g.json doesn't parse
import os, glob, json, shutil
H = '/fh/fast/matsen_e/dralph/partis-germline-inference-heldout'
bad = H + '/rep-base10-vsearch-rec-n'
if os.path.isdir(bad):
    shutil.rmtree(bad); print('removed', bad)
for f in glob.glob(H + '/rep-*/ratio/**/afrec-g.json', recursive=True):
    try:
        json.load(open(f))
    except Exception as e:
        shutil.rmtree(os.path.dirname(f)); print('removed (bad json)', os.path.dirname(f))
print('ok; recordings now:', len(glob.glob(H + '/rep-*/ratio/**/afrec-g.json', recursive=True)))
