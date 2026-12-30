# copy the experiment code from /tmp/dralph/alrm/af into experiments/allele-finding/ on branch allele-finding-experiments (/tmp/dralph/wt-af) and
# commit it, if anything changed: commit_code.py "<commit message>"
import subprocess, sys, os, glob
repo = '/tmp/dralph/wt-af'
msg = sys.argv[1]
assert subprocess.run(['git', '-C', repo, 'branch', '--show-current'], capture_output=True, text=True).stdout.strip() == 'allele-finding-experiments'
subprocess.check_call([sys.executable, '/tmp/dralph/alrm/af/checks/copy_to_repo.py', repo])
for f in glob.glob(repo + '/experiments/allele-finding/**/*', recursive=True):  # backups and copies of partis files stay out of git
    b = os.path.basename(f)
    if os.path.isfile(f) and ('-before-' in b or b.startswith('allelefinder') or b.startswith('wt-ratio-rec')):
        os.remove(f)
subprocess.check_call(['git', '-C', repo, 'add', 'experiments/allele-finding'])
if subprocess.run(['git', '-C', repo, 'diff', '--cached', '--quiet']).returncode == 0:
    print('nothing changed'); sys.exit(0)
trailer = '\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\nClaude-Session: https://claude.ai/code/session_01Jm486eFS5PFnjK4xpw98S6\n'
subprocess.check_call(['git', '-C', repo, 'commit', '-q', '-m', msg + trailer])
subprocess.check_call(['git', '-C', repo, 'push', '-q', 'origin', 'allele-finding-experiments'])
print(subprocess.run(['git', '-C', repo, 'log', '--oneline', '-1'], capture_output=True, text=True).stdout.strip())
