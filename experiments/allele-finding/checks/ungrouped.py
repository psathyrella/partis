# reads in the recording that are in no collapse group, by mutation count (<= 23 or more), on a few -vsearch-rec runs
import json
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
for O in [B + '/rep-base10-vsearch-rec/ratio/sample/tang-AG391/mm-2/seed-1', B + '/rep-clonal-vsearch-rec/ratio/geometric-5/e2e/template-removed/mm-2/seed-1', B + '/rep-base10-vsearch-rec/ratio/sample/tang-AG391/mm-1/seed-1']:
    rec = json.load(open(O + '/afrec.json'))
    grouped = set(u for g in rec['groups'] for u in g)
    lo = sum(1 for u, (g, n, m) in rec['reads'].items() if u not in grouped and n <= 23)
    hi = sum(1 for u, (g, n, m) in rec['reads'].items() if u not in grouped and n > 23)
    tot_hi = sum(1 for u, (g, n, m) in rec['reads'].items() if n > 23)
    print('%-75s reads %d, grouped %d; not grouped: <= 23 mutations %d, > 23 %d (of %d with > 23)' % (O[len(B) + 1:], len(rec['reads']), len(grouped), lo, hi, tot_hi))
