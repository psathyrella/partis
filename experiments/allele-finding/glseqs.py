# dump a germline dir's V seqs as json: glseqs.py <germline dir (with igh/)> <out.json>
import sys, json
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
glfo = glutils.read_glfo(sys.argv[1], 'igh')
json.dump(glfo['seqs']['v'], open(sys.argv[2], 'w'))
