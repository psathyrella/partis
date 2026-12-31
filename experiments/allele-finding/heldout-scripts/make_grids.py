# held-out copy of the development simulation grid (plan step 8): the same lines as the development grids, with seeds 1-3 -> 11-13 and the root
# partis-germline-inference -> partis-germline-inference-heldout. Only what the 192 whole-repertoire runs and af1 use: af1 (264), e2e ratio
# (24), base10 sample (16), clonal geometric-5 base10/sample + e2e (40). Writes the grid files under the held-out root's runs/.
import re, os
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
H = B + '-heldout'
def heldout(l):
    l = l.replace(B + '/runs/', H + '/runs/')  # output dirs only: inputs (the SHM tables) stay where they are
    l = re.sub(r'/seed-(\d+)\b', lambda m: '/seed-%d' % (int(m.group(1)) + 10), l)
    l = re.sub(r'--seed (\d+)\b', lambda m: '--seed %d' % (int(m.group(1)) + 10), l)
    assert B + '/runs/' not in l and H + '/runs/' in l
    return l
def write(name, lines):
    f = H + '/runs/' + name
    os.makedirs(os.path.dirname(f), exist_ok=True)
    open(f, 'w').write('\n'.join(lines) + '\n')
    print('%-32s %d lines, seeds %s' % (name, len(lines), sorted(set(re.findall(r'--seed (\d+)', ' '.join(lines))))))
rd = lambda f: [l.strip() for l in open(f) if l.strip()]
write('af1/grid.txt', [heldout(l) for l in rd(B + '/runs/af1/grid.txt')])
write('e2e/grid.txt', [heldout(l) for l in rd(B + '/runs/e2e/grid.txt') if '/e2e/ratio/' in l])
write('base10/grid10.txt', [heldout(l) for l in rd(B + '/runs/base10/grid10.txt') if '/sample/' in l])
write('clonal/grid-geometric-5.txt', [heldout(l) for l in rd('/tmp/dralph/alrm/clonal/grid-geometric-5.txt') if '/gls/' not in l])
