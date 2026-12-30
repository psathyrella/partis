# compare the replay's main calls (score.json 'main') with the harness's own evaluator (performance-final.yaml) for every scored run
import json, glob, yaml
n, ndiff = 0, 0
for f in glob.glob('/tmp/dralph/alrm/af/rep/af1/**/score.json', recursive=True):
    d = json.load(open(f))
    perf = yaml.safe_load(open(d['run'] + '/partis/performance-final.yaml'))
    a = (len(d['main']['missing']), len(d['main']['spurious']))
    b = (perf['n-missing-exact'], perf['n-spurious-exact'])
    n += 1
    if a != b:
        ndiff += 1
        print(d['run'].split('af1/')[1], 'replay', d['main'], 'harness', perf['missing'], perf['spurious'])
print('%d runs, %d differ' % (n, ndiff))
