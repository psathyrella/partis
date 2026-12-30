f = '/tmp/dralph/alrm/af/REPORT.md'
s = open(f).read()
def rep(a, b):
    global s
    assert s.count(a) == 1, a[:80]
    s = s.replace(a, b)
rep("A scan of r with removal alone puts the best r at 0.4–0.5 at every sample size from 500 to 20,000 reads.",
    "A scan of r with removal alone puts the best r at 0.4–0.6 at every sample size from 500 to 20,000 reads.")
rep("and does almost nothing at 2,000 and 5,000 reads, where it never has enough reads to be confident (section 4.5). The spurious alleles left are mostly ones with no allele within 8 SNPs to test against.",
    "and does almost nothing at 2,000 and 5,000 reads, where it never has enough reads to be confident (section 4.5).")
rep("In the realistic runs it removes 8–23 missing alleles per 16 runs at every sample size, with 0–3 more spurious except under main's removal at 20,000 reads (+10) (section 4.5).",
    "In the realistic runs it removes 2–20 missing alleles per 16 runs at each sample size, with no more spurious at 2,000 and 5,000 reads, and 3 (#500) or 10 (main's removal) more at 20,000 (section 4.5).")
rep("using all 20,000 reads or only the first 2,000 or 5,000,", "using all 20,000 reads or 2,000 or 5,000 reads chosen at random (`--n-random-queries`),")
rep("""| 2,000 | 276 / 828 | main | 225 / 27 | 222 / 23 | 173 / 28 (201) |
| | | #500 | 111 / 72 | 111 / 68 | 96 / 73 (169) |
| 5,000 | 119 / 620 | main | 219 / 24 | 203 / 23 | 143 / 29 (172) |
| | | #500 | 94 / 66 | 93 / 65 | 77 / 71 (148) |""",
"""| 2,000 | 278 / 834 | main | 224 / 32 | 224 / 29 | 157 / 32 (189) |
| | | #500 | 118 / 79 | 118 / 75 | 91 / 79 (170) |
| 5,000 | 128 / 622 | main | 218 / 21 | 201 / 20 | 116 / 24 (140) |
| | | #500 | 101 / 57 | 100 / 55 | 70 / 59 (129) |""")
rep("""| 500 | 509 / 66 (575) | 246 / 277 (523) | 284 / 194 (478) | 322 / 165 (487) | 368 / 120 (488) | 412 / 93 (505) |
| 2,000 | 426 / 57 (483) | 138 / 238 (376) | 176 / 166 (342) | 221 / 126 (347) | 279 / 101 (380) | 323 / 84 (407) |
| 5,000 | 420 / 46 (466) | 124 / 200 (324) | 155 / 141 (296) | 200 / 110 (310) | 256 / 75 (331) | 302 / 66 (368) |""",
"""| 500 | 491 / 69 (560) | 225 / 334 (559) | 267 / 255 (522) | 293 / 198 (491) | 350 / 135 (485) | 387 / 111 (498) |
| 2,000 | 419 / 66 (485) | 128 / 278 (406) | 164 / 183 (347) | 224 / 147 (371) | 257 / 114 (371) | 303 / 91 (394) |
| 5,000 | 418 / 48 (466) | 124 / 217 (341) | 166 / 146 (312) | 207 / 115 (322) | 262 / 86 (348) | 302 / 68 (370) |""")
rep("with the best finder, 97 / 73, 78 / 72 and 29 / 54 at 2,000, 5,000 and 20,000 reads, against #500's 96 / 73, 77 / 71 and 28 / 63. The only gain is 9 spurious alleles at 20,000 reads,",
    "with the best finder, 29 / 54 at 20,000 reads, against #500's 28 / 63. The gain is 9 spurious alleles,")
rep("""| 2,000 | main | 196 / 28 | 173 / 28 |
| | #500 | 104 / 73 | 96 / 73 |
| 5,000 | main | 160 / 29 | 143 / 29 |
| | #500 | 82 / 71 | 77 / 71 |""",
"""| 2,000 | main | 177 / 32 | 157 / 32 |
| | #500 | 99 / 79 | 91 / 79 |
| 5,000 | main | 131 / 24 | 116 / 24 |
| | #500 | 72 / 59 | 70 / 59 |""")
rep("removed many real low-read alleles (2,000 reads, #500: missing 96 → 146).", "removed many real low-read alleles (2,000 reads, #500: missing 96 → 146, on subsamples of the first 2,000 reads, before the switch to random reads).")
rep("""| realistic, 2,000 reads | main | 173 / 28 | 173 / 28 | 173 / 28 | 177 / 28 | 178 / 28 |
| | #500 | 96 / 73 | 96 / 73 | 96 / 73 | 96 / 73 | 102 / 72 |
| realistic, 5,000 reads | main | 143 / 29 | 144 / 29 | 145 / 29 | 148 / 29 | 149 / 29 |
| | #500 | 77 / 71 | 77 / 71 | 78 / 68 | 80 / 63 | 86 / 63 |""",
"""| realistic, 2,000 reads | main | 157 / 32 | 158 / 32 | 158 / 32 | 161 / 32 | 161 / 32 |
| | #500 | 91 / 79 | 91 / 79 | 91 / 79 | 94 / 79 | 95 / 78 |
| realistic, 5,000 reads | main | 116 / 24 | 116 / 24 | 117 / 24 | 122 / 24 | 123 / 24 |
| | #500 | 70 / 59 | 72 / 59 | 72 / 55 | 75 / 52 | 80 / 52 |""")
rep("and costs at most 1 missing allele at 2,000 and 5,000.", "and costs at most 2 missing alleles at 2,000 and 5,000.")
rep("the totals are 169, 146 and 76 at 2,000, 5,000 and 20,000 reads, against 201, 172 and 81 for main's removal with the same finder.",
    "the totals are 170, 127 and 76 at 2,000, 5,000 and 20,000 reads, against 189, 140 and 81 for main's removal with the same finder.")
open(f, 'w').write(s)
