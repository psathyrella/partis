# split one simulated sample's reads at random (seed 0) into two disjoint halves, each written as a simulation file with the same germline info.
# split_half.py <simu.yaml> <out dir>   writes <out dir>/h0/simu.yaml and <out dir>/h1/simu.yaml (and links each germlines/ to the run's)
import sys, os, random
from partis import utils
infn, odir = sys.argv[1], sys.argv[2]
glfo, alist, _ = utils.read_output(infn)
uids = sorted(u for l in alist for u in l['unique_ids'])
random.Random(0).shuffle(uids)
h0 = set(uids[:len(uids) // 2])
for ih, keep in enumerate([lambda u: u in h0, lambda u: u not in h0]):
    hd = '%s/h%d' % (odir, ih)
    os.makedirs(hd, exist_ok=True)
    out = []
    for l in alist:
        iseqs = [i for i, u in enumerate(l['unique_ids']) if keep(u)]
        if len(iseqs) == 0:
            continue
        nl = utils.get_full_copy(l, glfo)
        if len(iseqs) < len(l['unique_ids']):
            utils.restrict_to_iseqs(nl, iseqs, glfo, remove_tree=True)
        out.append(nl)
    utils.write_annotations(hd + '/simu.yaml', glfo, out, utils.simulation_headers)
    gl = os.path.dirname(os.path.abspath(infn)) + '/germlines'
    if not os.path.exists(hd + '/germlines'):
        os.symlink(gl, hd + '/germlines')
    print('%s: %d reads' % (hd, sum(len(l['unique_ids']) for l in out)))
