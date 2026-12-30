# the stage renames in plot titles, captions, index text and comments of the prototype, protoplots, the link and the neighbour test; edits go into a
# copy, which must compile, and then atomically replaces the file (os.replace), so a job starting meanwhile never reads a half-edited file.
# Code names (stage1(), stage3_null_w0, 'stage1-' file names) have no space and are left alone.
import re, os, shutil, py_compile, sys
sys.path.insert(0, '/tmp/dralph/alrm/af/checks')
names = [('1', 'single-position test'), ('2', 'grouping'), ('3', 'group test')]
def rename(part):
    for n, new in names:
        part = re.sub(r"\b[Ss]tage %s's\b" % n, 'the ' + new + "'s", part)
        part = re.sub(r'\bStage %s\b' % n, new[0].upper() + new[1:], part)
        part = re.sub(r'\bstage %s\b' % n, new, part)
    part = re.sub(r'\b(in|by|with|pass|passes|that|where|from|of|after|before|to|on|than|at|for|and|or|as) (single-position test|group test)\b', r'\1 the \2', part)
    return part.replace('the the ', 'the ').replace('goes to\\ngrouping grouping', 'goes to\\ngrouping')
for b in ['levelfree-frozen8.py', 'protoplots.py', 'link.py', 'i1v2.py']:
    f = '/tmp/dralph/alrm/af/' + b
    s = open(f).read()
    new = rename(s)
    if new == s:
        continue
    tmp = f + '.new'
    open(tmp, 'w').write(new)
    py_compile.compile(tmp, doraise=True)
    shutil.copy2(f, f.replace('.py', '-before-rename-stages.py'))
    for a, c in zip(s.split('\n'), new.split('\n')):
        if a != c:
            print('%s: %s' % (b, c.strip()[:200]))
    os.replace(tmp, f)
