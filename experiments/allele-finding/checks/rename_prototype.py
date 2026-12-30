# names (user, 2026-12-30): "the prototype" = all of the new allele finding (the new-allele search, the link, the neighbour test); "the new-allele search"
# = what was called the prototype (levelfree-frozen8.py); "new baseline" / "combined baseline" dropped. Report and plan; prints changed lines.
import re, shutil
SETTINGS = ('the new-allele search with pooled h(x) (two passes), the group test fix, w ≤ 50, the h(x) fix, single-position test threshold 3, smoothed h(x), '
            'consensus-extend, every read of each clone kept (vsearch collapse), reads moved to a closer template (`--cross-closest`), and the bins where no carrier can be '
            'left out (`--drop-top-bins`); then the link, leaving out reads closer to another allele (`--link-closest`); then the neighbour test at b = 0.1; the link and '
            'the neighbour test use the new-allele search\'s pooled h(x). All three ignore reads with more than 23 V mutations, as main does')
specific = [
 ('- **The prototype:** the replacement allele finding being tested (`levelfree-frozen8.py`; earlier versions frozen1–frozen7). Its steps are below (section 2.3).',
  '- **The prototype:** our replacement for allele finding: the new-allele search, then the link, then the neighbour test. Current settings: %s.\n- **New-allele search:** the part of the prototype that finds new alleles (`levelfree-frozen8.py`; earlier versions frozen1–frozen7); its steps are below (section 2.3). Called "the prototype" before 2026-12-30.' % SETTINGS),
 ('- **New baseline:** the finder from section 4.7 on: pooled h(x), the group test fix, w ≤ 50, the h(x) fix and the single-position test threshold 3, then the link and the neighbour test (b = 0.1).\n', ''),
 ('| **+ single-position test LR 3 (new baseline)** |', '| **+ single-position test LR 3 (used from here on)** |'),
 ('Three more changes on top of the new baseline.', 'Three more changes on top of the LR 3 row above.'),
 ('the new baseline is identical there', 'the LR 3 row is identical there'),
 ('| new baseline (vsearch collapse) |', '| the LR 3 row above (vsearch collapse) |'),
 ('the new baseline on the old recording', 'the LR 3 row on the old recording'),
 ('(new baseline, before keep every read;', '(the LR 3 row above, before keep every read;'),
]
for f in ['/tmp/dralph/alrm/af/REPORT.md', '/tmp/dralph/alrm/plan.md']:
    shutil.copy2(f, f.replace('.md', '-before-rename-prototype.md'))
    s = open(f).read()
    for a, b in specific:
        s = s.replace(a, '\x00' + b + '\x01')  # protect the replacements from the general rule
    parts = re.split(r'(\x00.*?\x01|`[^`]*`)', s, flags=re.S)
    out = []
    for i, p in enumerate(parts):
        if p.startswith('\x00') or p.startswith('`'):
            out.append(p.strip('\x00\x01')); continue
        p = re.sub(r"\bThe prototype's\b", "The new-allele search's", p)
        p = re.sub(r"\bthe prototype's\b", "the new-allele search's", p)
        p = re.sub(r'\bThe prototype\b', 'The new-allele search', p)
        p = re.sub(r'\bthe prototype\b', 'the new-allele search', p)
        p = re.sub(r'\bprototype\b', 'new-allele search', p)
        out.append(p)
    new = ''.join(out)
    old = open(f).read()
    for a, b in zip(old.split('\n'), new.split('\n')):
        if a != b:
            print('%s: %s' % (f.split('/')[-1], b[:200]))
    open(f, 'w').write(new)
