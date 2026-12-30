f = '/tmp/dralph/alrm/af/REPORT.md'
s = open(f).read()

def rep(a, b):
    global s
    assert a in s, a[:70]
    s = s.replace(a, b)

a = s.index('## 1. Bottom line'); b = s.index('## 2. Background')
s = s[:a] + """## 1. Bottom line

1. **Main's allele finding misses many alleles in simulation.** On a 253-run single-gene grid, at least one new allele is missed in 88 runs, and a spurious allele is called in 50. It fails for several unrelated reasons, each in a different part of parameter space (section 4.1).
2. **A prototype that drops main's line fits does far better in simulation:** 0 runs with a missing allele and 1 with a spurious one on the same grid. In simulated whole repertoires (48 runs, main's removal), missing alleles fall from 334 to 80, and to 51 with a smoothed shared curve h(x), with about the same number of spurious alleles (sections 4.2, 4.3).
3. **Giving allele finding the alleles that removal removed (the "link")** lets it test each one directly. That takes missing alleles from 51 to 30 in those 48 runs, at the cost of 10 more spurious (section 4.3).
4. **For PR #500 (allele removal), sample size decides it** (section 4.4). The prototype and the link re-add nearly every removed present allele with >= 100 reads, and about half of those with fewer. So at 20,000 reads per repertoire, main's removal and #500 end about even with the best finder. At 2,000 and 5,000 reads, where most alleles have < 100 reads, #500 has far fewer missing alleles. Its cost, about 2.5 extra spurious alleles per repertoire (mostly at high SHM), doesn't change with sample size, and is what testing kept alleles for presence (I1) would remove. A scan of r with removal alone puts the best r at 0.4–0.5 at every sample size from 500 to 20,000 reads.
5. **Real data: the results in section 5 are not usable.** Nearly all of them come from the Rubelt twins data, which its README describes as unusable (paired reads that barely overlap, with sequencing errors and Ns clustered there), and conclusions about "real data" need several studies anyway. Real data is deferred until the simulation work is done; it will then be used, across several studies, only to check the simulation and to find failure shapes to rebuild in it.

""".replace('>=', '≥') + s[b:]

rep('## 5. Results on real data\n', """## 5. Results on real data

**Not usable.** Everything in this section except the Briney rows comes from the Rubelt twins data (`/fh/fast/matsen_e/data/rubelt-heritable-influence/README.md`: "this data is pretty much crap"; the paired reads barely overlap, sequencing errors and Ns cluster at V positions of about 170–210, and germline inference on it gives dozens of false novel V alleles). Any statement about real data also needs several studies with different protocols, not one. P17 in particular was found and measured only on Rubelt memory samples, so whether it's a partis problem is open. The section is kept as a record of what was run.
""")

new = """### 4.3 Smoothed h(x), free bins, refit, and the link (frozen8, `link.py`)

**frozen8** (`levelfree-frozen8.py`, md5 f6e08707…) is frozen7 with three options:
- `--smooth-h`: replace h(x) with its non-decreasing (isotonic) fit, weighted by the reads at each x. h(x) is noisy where few reads have that many mutations, and that noise reaches every position's fit.
- `--free-bins 3`: in stage 3, the SHM part may take any value at x = 1–3, so ρ is decided by x = 0 and x > 3.
- `--stage3-refit`: in stage 3, refit one multiplier on the group's SHM rates separately under ρ = 0 and ρ free, rather than reusing stage 1's rates fitted with ρ free.

Single-gene af1 (264 runs, runs with ≥ 1 missing / ≥ 1 spurious): frozen7 0 / 1; smoothed 0 / 2; free bins 0 / 1; smoothed + free bins + refit 0 / 0. Whole repertoires (48 runs; missing / spurious summed over 24 runs per removal):

| removal | frozen7 | smoothed | free bins | smoothed + free bins | smoothed + free bins + refit |
|---|---|---|---|---|---|
| main | 80 / 66 | 51 / 63 | 82 / 62 | 52 / 62 | 54 / 58 |
| #500 | 53 / 100 | 40 / 90 | 53 / 92 | 40 / 88 | 42 / 86 |

Smoothing h(x) helps at multipliers 0.15–1. Free bins change little, as expected in a simulation whose positions follow h(x) by construction.

**The link** (`link.py`). Allele finding gets the alleles removal removed. For each kept template, it tests each removed allele of the same length within 8 SNPs as a candidate with known positions and bases (stage 3 on the template's reads, with each position's null rate fitted with ρ = 0). Reads already explained by the prototype's own new alleles are left out, and candidates compete: the best passing one is accepted, its reads move to it, and the rest are tested again. A candidate needs ≥ 10 reads with all its SNPs. This is the test the count-fitting removal rules (fit1–fit9) made, moved to allele finding, where the per-read mutations exist.

Whole repertoires, missing / spurious summed over 24 runs per removal:

| removal | today (main's finding) | frozen7 | frozen7 + link | smoothed | smoothed + link |
|---|---|---|---|---|---|
| main | 334 / 60 | 80 / 66 | 38 / 78 | 51 / 63 | 30 / 73 |
| #500 | 223 / 110 | 53 / 100 | 31 / 106 | 40 / 90 | 26 / 96 |

### 4.4 Removal rules, by sample size

**Realistic runs:** 16 of the 28 from #500's tests (the inferred V sets of 4 real samples — Tang AG391, Briney 326780-1, Rubelt 1B naive, Wyatt 10x fs-d1 — at their usage; 4 multipliers; 1 seed; 900 simulated alleles in total). Each is replayed under each removal, using all 20,000 reads or only the first 2,000 or 5,000, and scored after removal, after main's finding, and after the best finder (smoothed h(x) + link). Missing / spurious summed over the 16 runs, total in parentheses:

| reads per run | simulated alleles with < 10 / < 100 reads | removal | after removal | + main's finding | + best finder |
|---|---|---|---|---|---|
| 2,000 | 276 / 828 | main | 225 / 27 | 222 / 23 | 173 / 28 (201) |
| | | #500 | 111 / 72 | 111 / 68 | 96 / 73 (169) |
| 5,000 | 119 / 620 | main | 219 / 24 | 203 / 23 | 143 / 29 (172) |
| | | #500 | 94 / 66 | 93 / 65 | 77 / 71 (148) |
| 20,000 | 5 / 265 | main | 214 / 20 | 156 / 19 | 50 / 31 (81) |
| | | #500 | 90 / 57 | 81 / 57 | 28 / 63 (91) |

Which removed present alleles the finder adds back (20,000 reads, frozen7), by the allele's true reads in the run:

| true reads | 0–9 | 10–29 | 30–99 | 100–299 | 300–999 | 1000+ |
|---|---|---|---|---|---|---|
| present alleles | 5 | 78 | 182 | 256 | 313 | 66 |
| removed by main's rule / re-added | 5 / 0 | 47 / 19 | 61 / 31 | 50 / 48 | 48 / 48 | 3 / 3 |
| removed by #500 / re-added | 5 / 0 | 34 / 15 | 25 / 17 | 16 / 14 | 10 / 10 | 0 / 0 |

So the finder repairs main's removal for alleles with ≥ 100 reads. #500's gain is in the low-read alleles the finder can't rescue, which most alleles are in small repertoires. #500's extra spurious alleles are about 2.5 per repertoire: about 7 per repertoire at multiplier 2, under 1 at multipliers 0.15–1.

**r scan, removal alone** (all 28 realistic runs, `i2_rule.py`; missing / spurious, total in parentheses):

| reads per run | main | r = 0.3 | r = 0.4 | r = 0.5 | r = 0.6 | r = 0.7 |
|---|---|---|---|---|---|---|
| 500 | 509 / 66 (575) | 246 / 277 (523) | 284 / 194 (478) | 322 / 165 (487) | 368 / 120 (488) | 412 / 93 (505) |
| 2,000 | 426 / 57 (483) | 138 / 238 (376) | 176 / 166 (342) | 221 / 126 (347) | 279 / 101 (380) | 323 / 84 (407) |
| 5,000 | 420 / 46 (466) | 124 / 200 (324) | 155 / 141 (296) | 200 / 110 (310) | 256 / 75 (331) | 302 / 66 (368) |
| 20,000 | 413 / 39 (452) | 120 / 185 (305) | 155 / 136 (291) | 195 / 95 (290) | 255 / 71 (326) | 303 / 58 (361) |

**A read-count cutoff on the ratio rule** (an allele with ≥ 100 reads isn't kept by the ratio test, and is left to the finder): with the best finder, 97 / 73, 78 / 72 and 29 / 54 at 2,000, 5,000 and 20,000 reads, against #500's 96 / 73, 77 / 71 and 28 / 63. The only gain is 9 spurious alleles at 20,000 reads, and it would lose high-count alleles the finder can't add back (alleles differing only in the excluded ends, of a different length, or more than 8 SNPs from any kept allele), so it's left out.

"""
rep('## 5. Results on real data', new + '## 5. Results on real data')

a = s.index('## 6. Options for the decision'); b = s.index('## 7. Files and setup')
s = s[:a] + """## 6. Options for the decision

- **Main's fits aren't worth patching one check at a time.** They miss for separate reasons in separate corners (P9, low prevalence, P15, candidate ratios), and in whole repertoires they re-add few alleles, especially at high SHM.
- **The prototype's model is the better core in simulation,** with h(x) smoothed.
- **Removal: #500's ratio rule at r = 0.5,** which helps most in small repertoires. Its cost is absent alleles it keeps, which nothing tests again.
- **Next: I1, testing every kept allele for presence,** against removed alleles and new alleles as well as kept ones (the first try, against kept alleles only, failed: section 4.2). With it, #500 could keep its lower count of missing alleles without its extra spurious ones.
- **Real data afterwards,** across several studies with different protocols, to check the simulation and find failure shapes to rebuild in it (including whether P17 exists outside Rubelt).
- **Judge changes on whole-repertoire simulations at several sample sizes,** not single-gene simulations, whose background is too clean.

""" + s[b:]
open(f, 'w').write(s)
