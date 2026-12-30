# alleles whose final result (after I1) differs between two tags, #500 whole repertoires: diff_tags.py <tagA> <tagB>
import json, sys
tA, tB = sys.argv[1:3]
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/'
for O in [l.strip() for l in open('/tmp/dralph/alrm/af/ratio-dirs.txt')]:
    a = json.load(open(O + '/score-%s.json' % tA))['f8i1-%s-t0.1' % tA]; b = json.load(open(O + '/score-%s.json' % tB))['f8i1-%s-t0.1' % tB]
    for kind in ['missing', 'spurious']:
        for g in sorted(set(a[kind]) ^ set(b[kind])):
            print('%-75s %-8s %-6s %s' % (O[len(B):], kind, 'gained' if g in b[kind] else 'lost', g))
