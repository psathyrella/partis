f = '/tmp/dralph/alrm/af/REPORT.md'
s = open(f).read()
def rep(a, b):
    global s
    assert s.count(a) == 1, a[:70]
    s = s.replace(a, b)

rep("""That takes missing alleles from 51 to 30 in those 48 runs, at the cost of 10 more spurious (section 4.3).""",
"""That takes missing alleles from 51 to 30 in those 48 runs, at the cost of 10 more spurious (section 4.3). In the realistic runs it removes 8–23 missing alleles per 16 runs at every sample size, with 0–3 more spurious except under main's removal at 20,000 reads (+10) (section 4.5).""")

rep("""and is what testing kept alleles for presence (I1) would remove. A scan""",
"""and is what testing kept alleles for presence (I1) is for. A scan""")

rep("""5. **Real data: the results in section 5""", """5. **I1 (testing each kept allele against its neighbours) removes a third of #500's spurious alleles at 20,000 reads** (63 → 42, for 6 more missing), and does almost nothing at 2,000 and 5,000 reads, where it never has enough reads to be confident (section 4.5). The spurious alleles left are mostly ones with no allele within 8 SNPs to test against.
6. **Real data: the results in section 5""")

new = """### 4.5 The link on realistic runs, and I1

**The link, realistic runs.** Same 16 runs per removal as section 4.4, finder with smoothed h(x), without and with the link. Missing / spurious summed over the 16 runs:

| reads per run | removal | smoothed | smoothed + link |
|---|---|---|---|
| 2,000 | main | 196 / 28 | 173 / 28 |
| | #500 | 104 / 73 | 96 / 73 |
| 5,000 | main | 160 / 29 | 143 / 29 |
| | #500 | 82 / 71 | 77 / 71 |
| 20,000 | main | 58 / 21 | 50 / 31 |
| | #500 | 30 / 60 | 28 / 63 |

The link gains less under #500 because #500 removes fewer present alleles to begin with. Its gain at small sizes is limited by the ≥ 10 reads it needs with all of a candidate's SNPs.

**I1** (`i1v2.py`) runs after the prototype and the link. For each allele X that removal kept (with ≥ 10 reads), and each other allele N in the final set (kept, new, or re-added by the link) of the same length within 8 SNPs:
- pool the reads assigned to X and to N's template, and express each read relative to N's sequence;
- at the positions where X and N differ, fit the prototype's stage 3 with N as the template and X as the candidate: ρ is the share of the pooled reads that have X's bases because of their germline, the rest being N's reads mutated by SHM;
- find the 95% upper bound on ρ (profile likelihood, 2 × Δ(negative log likelihood) = 3.84).

X is removed if some N gives an upper bound below a bound b. With few reads the upper bound is high, so X stays: I1 removes only alleles whose reads are confidently explained by a neighbour. A first version that kept X only if a test showed it present removed many real low-read alleles (2,000 reads, #500: missing 96 → 146). Example: in a Tang run at multiplier 2 with 20,000 reads, absent alleles kept by #500 next to a present allele (hot-spot neighbours) had ρ 0.03–0.13 and upper bounds 0.065–0.14; real second alleles were mostly 0.25–0.85.

Missing / spurious summed over the runs (realistic: 16 per removal; e2e: 24 per removal), after smoothed + link, then with I1 at each bound b:

| runs | removal | no I1 | b = 0.05 | b = 0.1 | b = 0.15 | b = 0.2 |
|---|---|---|---|---|---|---|
| realistic, 2,000 reads | main | 173 / 28 | 173 / 28 | 173 / 28 | 177 / 28 | 178 / 28 |
| | #500 | 96 / 73 | 96 / 73 | 96 / 73 | 96 / 73 | 102 / 72 |
| realistic, 5,000 reads | main | 143 / 29 | 144 / 29 | 145 / 29 | 148 / 29 | 149 / 29 |
| | #500 | 77 / 71 | 77 / 71 | 78 / 68 | 80 / 63 | 86 / 63 |
| realistic, 20,000 reads | main | 50 / 31 | 51 / 31 | 55 / 31 | 61 / 31 | 65 / 31 |
| | #500 | 28 / 63 | 31 / 54 | 34 / 42 | 39 / 37 | 51 / 35 |
| e2e, 20,000 reads | main | 30 / 73 | 30 / 72 | 32 / 72 | 40 / 72 | 49 / 72 |
| | #500 | 26 / 96 | 26 / 92 | 29 / 85 | 34 / 82 | 49 / 79 |

b = 0.1 has the lowest total for #500 at 20,000 reads, and costs at most 1 missing allele at 2,000 and 5,000. b was chosen on these same runs. Under main's removal I1 only adds missing alleles, since main keeps few absent alleles. With #500 + smoothed + link + I1 at b = 0.1, the totals are 169, 146 and 76 at 2,000, 5,000 and 20,000 reads, against 201, 172 and 81 for main's removal with the same finder.

The spurious alleles I1 can't test are kept alleles with no allele within 8 SNPs: absent alleles that are the top of their removal group, and reads from distant genes at high SHM. These are now the largest source of spurious alleles. The present alleles that I1 removes at b = 0.1 haven't been inspected yet.

"""
rep('## 5. Results on real data\n', new + '## 5. Results on real data\n')

rep("""- **Next: I1, testing every kept allele for presence,** against removed alleles and new alleles as well as kept ones (the first try, against kept alleles only, failed: section 4.2). With it, #500 could keep its lower count of missing alleles without its extra spurious ones.""",
"""- **I1 at b = 0.1** after the prototype and the link: it removes a third of #500's spurious alleles at 20,000 reads, and leaves small samples alone (section 4.5). Still open: which present alleles it removes, and a test for kept alleles with no neighbour within 8 SNPs.
- **Next: clonal families in the whole-repertoire simulation** (every result so far uses singleton trees).""")
open(f, 'w').write(s)
