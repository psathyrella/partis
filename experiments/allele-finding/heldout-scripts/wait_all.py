# block until every held-out progress file says GRIDDONE, then print each one's failures (exit != 0) and counts
import time, os, re
H = '/fh/fast/matsen_e/dralph/partis-germline-inference-heldout/runs/'
files = ['af1/progress-orca04.txt', 'af1/progress-orca05.txt', 'e2e/progress-orca06.txt', 'base10/progress-conatus.txt', 'clonal/progress-ermine.txt']
while not all(os.path.exists(H + f) and 'GRIDDONE' in open(H + f).read() for f in files):
    time.sleep(120)
for f in files:
    s = open(H + f).read()
    print(f, len(re.findall(r' exit 0 ', s)), 'exit 0;', 'failed:', [l for l in s.split('\n') if ' exit ' in l and ' exit 0 ' not in l][:5])
print('HELDOUT-SIM-DONE')
