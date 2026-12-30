# rename the step I1 to "the neighbour test" in the report, plan and work log (the plan's ideas list keeps its id I1, and says what it became); prints each changed line
import re, shutil, sys
files = ['/tmp/dralph/alrm/af/REPORT.md', '/tmp/dralph/alrm/plan.md', '/tmp/dralph/alrm/af/OVERNIGHT.md']
special = [  # exact replacements first
    ('**I1 (testing each kept allele against its neighbours) removes', '**The neighbour test (testing each kept allele against its neighbours) removes'),
    ('- **I1:** for each kept allele, test whether it is present at all; remove it if not', '- **Neighbour test** (called I1 before 2026-12-30, after its number in plan.md\'s ideas list): for each kept allele, test whether its reads are explained by a neighbouring allele; remove it if so'),
    ('(I1 in the ', '(the neighbour test; I1 in the '),
    ('**A first try at I1**', '**A first try at the neighbour test**'),
    ('**I1** (`i1v2.py`)', '**The neighbour test** (`i1v2.py`)'),
    ('### 4.5 The link on real-set runs, and I1', '### 4.5 The link on real-set runs, and the neighbour test'),
    ('- **I1 at b = 0.1**', '- **The neighbour test at b = 0.1**'),
    ('- **I1. Template removal (P3), run on every kept allele', '- **I1 (implemented as the neighbour test, `af/i1v2.py`). Template removal (P3), run on every kept allele'),
    ('1. I1: done as', '1. The neighbour test (I1): done as'),
    ('   - I1: for each kept allele tested', '   - the neighbour test: for each kept allele tested'),
    ('   - I1, template removal run on every kept allele;', '   - I1 (the neighbour test), template removal run on every kept allele;'),
    ('no I1', 'no neighbour test'),
]
for f in files:
    shutil.copy2(f, f.replace('.md', '-before-rename-i1.md'))
    old = open(f).read().split('\n')
    new = []
    for line in old:
        l = line
        for a, b in special:
            l = l.replace(a, b)
        # the rest: I1 as the step's name, not the ideas list's range (I1–I10) or an idea id already handled
        l = re.sub(r"(?<![\w(–-])I1's\b", "the neighbour test's", l)
        l = re.sub(r'(?<![\w(–-])I1\b(?![–-]I\d)(?! \(the neighbour test\))(?! \(implemented)(?!\))', 'the neighbour test', l)
        l = l.replace('the the neighbour test', 'the neighbour test').replace('The the neighbour test', 'The neighbour test')
        new.append(l)
    for a, b in zip(old, new):
        if a != b:
            print('%s: %s' % (f.split('/')[-1], b[:230]))
    open(f, 'w').write('\n'.join(new))
