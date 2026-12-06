"""Copy only the four tested genomic slices from the original LAVA PLINK reference."""
import csv
from collections import Counter
from pathlib import Path
import sys

REF = Path(sys.argv[1])
directory = Path(sys.argv[2])
OUTPUT = directory / 'lava_1000G_EUR_four_loci'

def extension(ext):
    return Path(str(REF) + ext)

BED_MAGIC = b'\x6c\x1b\x01'
BASES = {b'A', b'C', b'G', b'T'}
with (Path(sys.argv[3])).open() as stream:
    intervals = {int(row['CHR']): (int(row['START']), int(row['STOP']))
                 for row in csv.DictReader(stream, delimiter='\t')}

with extension('.fam').open('rb') as fam:
    sample_count = sum(1 for _ in fam)
stride = (sample_count + 3) // 4
counts_by_byte = [Counter((value >> shift) & 3 for shift in (0, 2, 4, 6))
                  for value in range(256)]

def genotype_and_maf(src, index):
    src.seek(3 + index * stride)
    genotype_bytes = src.read(stride)
    if len(genotype_bytes) != stride:
        raise ValueError(f'Truncated BED at marker {index}')
    counts = [0, 0, 0, 0]
    for value in genotype_bytes:
        for key, n in counts_by_byte[value].items():
            counts[key] += n
    for j in range(sample_count % 4, 4) if sample_count % 4 else ():
        counts[(genotype_bytes[-1] >> (2*j)) & 3] -= 1
    denom = 2 * (sample_count - counts[1])
    maf = min(2*counts[0] + counts[2], 2*counts[3] + counts[2]) / denom if denom else 0
    return genotype_bytes, maf

selected = []
coloc_ids = []
with extension('.bim').open('rb') as bim:
    for index, line in enumerate(bim):
        chr_b, snp, cm, bp_b, a1, a2 = line.split()
        chr_num = int(chr_b)
        if chr_num not in intervals and chr_num != 5:
            continue
        bp = int(bp_b)
        if not ({a1, a2} <= BASES) or a1 == a2:
            continue
        if chr_num == 5:
            if 154300000 <= bp <= 155500000:
                coloc_ids.append((index, snp, chr_b, bp_b, a1, a2))
        else:
            start, stop = intervals[chr_num]
            if start <= bp <= stop:
                selected.append((index, snp, chr_b, bp_b, a1, a2, line))
snp_count = Counter(row[1] for row in selected)
position_count = Counter((row[2], row[3]) for row in selected)
OUTPUT.with_suffix('.fam').write_bytes(extension('.fam').read_bytes())
header = b'SNP\tCHR\tBP\tA1\tA2\tMAF_REF\n'
with extension('.bed').open('rb') as src, OUTPUT.with_suffix('.bed').open('wb') as bed, \
     OUTPUT.with_suffix('.bim').open('wb') as bim, OUTPUT.with_suffix('.tsv').open('wb') as metadata:
    if src.read(3) != BED_MAGIC:
        raise ValueError('Expected a SNP-major PLINK BED')
    bed.write(BED_MAGIC)
    metadata.write(header)
    retained = 0
    for index, snp, chr_b, bp_b, a1, a2, line in selected:
        if snp_count[snp] != 1 or position_count[(chr_b, bp_b)] != 1:
            continue
        genotype_bytes, maf = genotype_and_maf(src, index)
        if maf < 0.01:
            continue
        bed.write(genotype_bytes)
        bim.write(line)
        metadata.write(b'\t'.join((snp, chr_b, bp_b, a1, a2, f'{maf:.10g}'.encode())) + b'\n')
        retained += 1
print(f'LAVA reference: {sample_count} EUR individuals, {retained} SNPs in the four loci')
coloc_positions = Counter((row[2], row[3]) for row in coloc_ids)
with extension('.bed').open('rb') as src, (directory / 'five_q33_reference.tsv').open('wb') as metadata:
    metadata.write(header)
    for index, snp, chr_b, bp_b, a1, a2 in coloc_ids:
        if coloc_positions[(chr_b, bp_b)] != 1:
            continue
        _, maf = genotype_and_maf(src, index)
        if maf >= 0.01:
            metadata.write(b'\t'.join((snp, chr_b, bp_b, a1, a2, f'{maf:.10g}'.encode())) + b'\n')
