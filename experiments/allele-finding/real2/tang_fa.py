# Tang 2020 AIRR tsv -> fasta of SEQUENCE_INPUT (the raw read), at most 100,000 reads chosen at random (seed 0). tang_fa.py <tsv> <fasta>
import sys, csv, random
rows = [(r['SEQUENCE_ID'], r['SEQUENCE_INPUT']) for r in csv.DictReader(open(sys.argv[1]), delimiter='\t')]
if len(rows) > 100000:
    rows = random.Random(0).sample(rows, 100000)
with open(sys.argv[2], 'w') as f:
    for u, s in rows:
        f.write('>%s\n%s\n' % (u, s))
print(sys.argv[1].split('/')[-1], len(rows))
