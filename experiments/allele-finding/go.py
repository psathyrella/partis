#!/usr/bin/env python
# one entry point, so every command is a plain 'python /tmp/dralph/alrm/af/go.py ...' (stdlib only; runs things under the partis venv):
#   go.py run <script.py> [args]          run a python script with the venv python, from the script's directory
#   go.py sh <script.sh> [args]           run a shell script (venv on PATH), from its directory, in the foreground
#   go.py bg <log> <script.sh> [args]     start a shell script detached (own session), output to <log>; prints its pid
#   go.py wait <log> <pattern> [secs]     block until <pattern> appears in <log> (poll every secs, default 30), then print the log's last lines
#   go.py kill <pid> ...                  kill these process groups (as started by 'bg')
import os, sys, subprocess, time, signal
VENV = '/home/dralph/work/partis/.venv'
env = dict(os.environ, PATH=VENV + '/bin:' + os.environ.get('PATH', ''), VIRTUAL_ENV=VENV, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
cmd, rest = sys.argv[1], sys.argv[2:]
while rest and '=' in rest[0] and not rest[0].startswith('-') and '/' not in rest[0].split('=')[0]:  # leading KEY=VALUE args set environment variables
    k, v = rest.pop(0).split('=', 1); env[k] = v
def absdir(p):
    return os.path.dirname(os.path.abspath(p))
if cmd == 'run':
    sys.exit(subprocess.call([VENV + '/bin/python', os.path.abspath(rest[0])] + rest[1:], cwd=absdir(rest[0]), env=env))
elif cmd == 'sh':
    sys.exit(subprocess.call(['bash', os.path.abspath(rest[0])] + rest[1:], cwd=absdir(rest[0]), env=env))
elif cmd == 'bg':
    log, script = rest[0], rest[1]
    p = subprocess.Popen(['bash', os.path.abspath(script)] + rest[2:], cwd=absdir(script), env=env, stdout=open(log, 'w'), stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, start_new_session=True)
    print('started pid (process group) %d, log %s' % (p.pid, log))
elif cmd == 'wait':
    log, pat = rest[0], rest[1]
    dt = float(rest[2]) if len(rest) > 2 else 30.
    while not (os.path.exists(log) and pat in open(log).read()):
        time.sleep(dt)
    print(''.join(open(log).readlines()[-5:]))
elif cmd == 'kill':
    for pid in rest:
        os.killpg(int(pid), signal.SIGTERM)
        print('killed group', pid)
else:
    sys.exit('unknown command ' + cmd)
