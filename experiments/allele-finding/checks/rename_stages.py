# rename stage 1 -> single-position test, stage 2 -> grouping, stage 3 -> group test in the report and plan (not inside `...`, so option names
# like --stage3-null-w0 stay); rewrite the template test step; add the old names to the glossary. Prints each changed line.
import re, shutil
files = ['/tmp/dralph/alrm/af/REPORT.md', '/tmp/dralph/alrm/plan.md']
names = [('1', 'single-position test'), ('2', 'grouping'), ('3', 'group test')]
def rename(text):
    out = []
    for i, part in enumerate(re.split(r'(`[^`]*`)', text)):
        if i % 2 == 1:  # inside backticks
            out.append(part); continue
        for n, new in names:
            part = re.sub(r"\b[Ss]tage[ -]%s's\b" % n, 'the ' + new + "'s", part)
            part = re.sub(r'\bStage[ -]%s\b' % n, new[0].upper() + new[1:], part)
            part = re.sub(r'\bstage[ -]%s\b' % n, new, part)
        part = re.sub(r'\b(in|by|with|pass|passes|that|where|from|of|after|before|to|on|than|at|for|and|or|as) (single-position test|group test)\b(?! (fix|threshold) \()', r'\1 the \2', part)
        part = part.replace('the the ', 'the ')
        out.append(part)
    return ''.join(out)
template_old = "4. **Template test:** keep the template if more reads have none of the group's bases than SHM changing the new allele's reads back would give."
template_new = "4. **Template test:** decide whether the template is present, or only the new alleles. Reads with none of the new alleles' bases come either from the template, or from a new allele's reads where SHM changed all of its new bases back. Fit the template's share of the reads, ρ_template, and keep the template if ρ_template ≥ 0.02 and the LR against ρ_template = 0 (no template) is at least 30. Otherwise remove it."
for f in files:
    shutil.copy2(f, f.replace('.md', '-before-rename-stages.md'))
    s = open(f).read()
    if template_old in s:
        s = s.replace(template_old, template_new)
    new = rename(s)
    if f.endswith('REPORT.md'):  # one line with the old names, in the glossary's steps
        anchor = '- **Stage 1:**' if '- **Stage 1:**' in s else None
        new = new.replace('**The steps**\n', '**The steps** (renamed 2026-12-30: stage 1 is now the single-position test, stage 2 grouping, stage 3 the group test; option names such as `--stage3-null-w0` keep the old names)\n', 1)
    for a, b in zip(s.split('\n'), new.split('\n')):
        if a != b:
            print('%s: %s' % (f.split('/')[-1], b[:250]))
    open(f, 'w').write(new)
