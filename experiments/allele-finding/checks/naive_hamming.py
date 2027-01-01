# V naive accuracy (Ralph & Matsen 2019, Fig 7: Hamming distance between true and inferred V naive sequences) of one method's final germline set on one
# simulated repertoire. The replay's reads (the uids in <replay dir>/afrec-s.json) are annotated with partis smith-waterman against that set (germline
# inference off), and for each read the distance between the true and inferred naive sequences is taken over the true V region, as
# bin/test-germline-inference.py v_naive_hamming() (reads whose inferred naive sequence has a different length than the true one are skipped and counted).
# Final sets as score_e2e.py: main (the replay's own partis final set), removal (the replay's post-removal set), or a prototype json applied to the
# post-removal set. Writes <replay dir>/nh/<method>.json.
# naive_hamming.py <run dir> <replay dir> <method: true (the simulated set) | main | removal | prototype json basename without .json, e.g. f8i1-m4evr-t0.1>
import sys, os, glob, json, shutil, subprocess, collections, copy
WT = os.environ.get('PARTIS_WT', os.path.expanduser('~/work/partis-ratio'))
sys.path.insert(0, WT)
from partis import glutils, utils
rdir, pdir, method = sys.argv[1:4]
odir = pdir + '/nh'
ofn = '%s/%s.json' % (odir, method)
if os.path.exists(ofn): sys.exit(0)
os.makedirs(odir, exist_ok=True)
rmdir = pdir + '/allele-removal' if os.path.isdir(pdir + '/allele-removal/igh') else pdir + '/allele-removal/germline-sets'
if method == 'true':  # the simulated set: the floor from annotation error alone
    glfo = glutils.read_glfo(rdir + '/germlines/simulation', 'igh')
elif method == 'main':
    mainfinal = glob.glob(rdir + '/partis/sw/germline-sets') or glob.glob(rdir + '/partis/hmm/germline-sets') or glob.glob(pdir + '/partis/sw/germline-sets')
    glfo = glutils.read_glfo(mainfinal[0], 'igh')
else:
    glfo = glutils.read_glfo(rmdir, 'igh')
    if method != 'removal':
        pr = json.load(open('%s/%s.json' % (pdir, method)))
        rm_genes = set(g for g, gfo in pr['genes'].items() if not gfo['keep_template'] and g in glfo['seqs']['v']) | set(g for g in pr.get('i1_remove', []) if g in glfo['seqs']['v'])
        for g, gfo in pr['genes'].items():
            for na in gfo['new']:
                if na.get('relinked') in pr.get('i1_remove', []): continue
                tmpl = na.get('template', g)
                if tmpl not in glfo['seqs']['v']: tmpl = g
                glutils.add_new_allele(glfo, {'gene' : glutils.choose_new_allele_name(tmpl, na['seq'])[0], 'seq' : na['seq'], 'template-gene' : tmpl})
        glutils.remove_genes(glfo, sorted(rm_genes))
gdir = '%s/%s-gl' % (odir, method)
glutils.write_glfo(gdir, glfo)
_, sim_antns, _ = utils.read_output(rdir + '/simu.yaml')
uids = set(json.load(open(pdir + '/afrec-s.json'))['spans'])
ffn = odir + '/reads.fa'
if not os.path.exists(ffn):
    tfn = '%s.%s.tmp' % (ffn, method)  # jobs of the same replay run at once: each writes its own, and os.replace() keeps one
    with open(tfn, 'w') as f:
        for l in sim_antns:
            for u, s in zip(l['unique_ids'], l['input_seqs']):
                if u in uids: f.write('>%s\n%s\n' % (u, s))
    os.replace(tfn, ffn)
swdir = '%s/%s-sw' % (odir, method)
env = dict(os.environ, PYTHONPATH=WT)
cmd = [sys.executable, WT + '/bin/partis', 'cache-parameters', '--infname', ffn, '--locus', 'igh', '--only-smith-waterman', '--initial-germline-dir', gdir,
       '--leave-default-germline', '--n-procs', os.environ.get('NPROCS', '16'), '--parameter-dir', swdir, '--random-seed', '1']
with open('%s/%s-sw.log' % (odir, method), 'w') as lf:
    subprocess.check_call(cmd, cwd=WT, env=env, stdout=lf, stderr=subprocess.STDOUT)
swfn = glob.glob(swdir + '/sw-cache-*.yaml')
assert len(swfn) == 1, swfn
_, inf_antns, _ = utils.read_output(swfn[0])
inf_naive = {l['unique_ids'][0] : l['naive_seq'] for l in inf_antns}
dists, n_len, n_fail = [], 0, 0
for sl in sim_antns:
    vb = sl['regional_bounds']['v']
    for u in sl['unique_ids']:
        if u not in uids: continue
        if u not in inf_naive: n_fail += 1; continue
        if len(inf_naive[u]) != len(sl['naive_seq']): n_len += 1; continue
        dists.append(utils.hamming_distance(sl['naive_seq'][vb[0] : vb[1]], inf_naive[u][vb[0] : vb[1]]))
out = {'method' : method, 'n_reads' : len(dists), 'n_length_mismatch' : n_len, 'n_not_annotated' : n_fail, 'sum' : int(sum(dists)),
       'mean' : sum(dists) / len(dists) if dists else None, 'frac_nonzero' : sum(d > 0 for d in dists) / len(dists) if dists else None,
       'hist' : sorted(collections.Counter(dists).items()), 'n_v_genes' : len(glfo['seqs']['v'])}
json.dump(out, open(ofn + '.tmp', 'w')); os.rename(ofn + '.tmp', ofn)
shutil.rmtree(swdir)
print('%s %s: mean %.4f over %d reads' % (pdir, method, out['mean'] or -1, len(dists)))
