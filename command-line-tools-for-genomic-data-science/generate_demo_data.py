#!/usr/bin/env python3
"""Generate entirely artificial local training files; no downloads."""
from pathlib import Path
import random

base = Path(__file__).resolve().parent / 'demo_data'
base.mkdir(exist_ok=True)
rng = random.Random(724)
reference = ''.join(rng.choice('ACGT') for i in range(1200))
reference = reference[:200] + 'GT' + reference[202:298] + 'AG' + reference[300:]
ref2 = ''.join(rng.choice('ACGT') for i in range(400))

def save(name, content):
    (base / name).write_text(content)

def fasta(name, seq):
    result = '>' + name + '\n'
    for i in range(0, len(seq), 60):
        result += seq[i:i+60] + '\n'
    return result

def fastq(records):
    result = ''
    for name, seq in records:
        result += '@' + name + '\n' + seq + '\n+\n' + 'I'*len(seq) + '\n'
    return result

save('reference.fa', fasta('chrToy1', reference) + fasta('chrToy2', ref2))
# Columns: gene, transcript, chromosome, strand, start, end, exons.
rows = [
    ('G01','G01','chrToy1','+',101,400,'(101-200,301-400)'),
    ('G02','G02','chrToy1','-',501,650,'(501-550,601-650)'),
    ('G01','G01.2','chrToy1','+',101,400,'(101-150,301-400)'),
    ('G03','G03','chrToy2','+',21,90,'(21-90)'),
    ('G04','G04','chrToy2','-',201,280,'(201-280)'),
    ('G02','G02.2','chrToy1','-',501,650,'(501-570,601-650)'),
    ('G05','G05','chrToy1','+',801,900,'(801-900)')]
text = ''
for row in rows:
    text += '\t'.join(str(x) for x in row) + '\n'
save('toy.genes', text)
save('conditionA.tsv', 'G01\t12\nG03\t8\nG02\t19\nG01\t6\nG05\t4\n')
save('conditionB.tsv', 'G02\t11\nG04\t20\nG01\t9\nG05\t7\n')
save('conditionC.tsv', 'G04\t14\nG02\t6\nG03\t10\nG01\t5\n')
save('samples.tsv', 'S1\tcontrol\t1\nS2\tcontrol\t2\nS3\tcontrol\t3\nS4\ttreated\t1\nS5\ttreated\t2\nS6\ttreated\t3\n')
save('exons.bed', 'chrToy1\t100\t200\tE1\nchrToy1\t300\t400\tE2\nchrToy1\t500\t550\tE3\n')
save('regions.bed', 'chrToy1\t150\t180\tR1\nchrToy1\t190\t310\tR2\nchrToy1\t700\t730\tR3\n')
save('merge.bed', 'chrToy1\t100\t180\nchrToy1\t160\t210\nchrToy1\t300\t400\n')
# Original synthetic GTF annotation, coordinates are 1-based inclusive.
gtf = ''
for a,b in [(101,200),(301,400)]:
    gtf += f'chrToy1\tdemo\texon\t{a}\t{b}\t.\t+\t.\tgene_id "G01"; transcript_id "G01";\n'
save('annotation.gtf',gtf)
save('annotation.gff3', '##gff-version 3\nchrToy1\tdemo\tgene\t101\t400\t.\t+\t.\tID=G01\nchrToy1\tdemo\tmRNA\t101\t400\t.\t+\t.\tID=T01;Parent=G01\nchrToy1\tdemo\texon\t101\t200\t.\t+\t.\tID=E1;Parent=T01\nchrToy1\tdemo\texon\t301\t400\t.\t+\t.\tID=E2;Parent=T01\n')
# DNA reads, with an artificial substitution at chrToy1 position 251.
alt = next(c for c in 'ACGT' if c != reference[250])
records = []
for i in range(24):
    start = 205 + i % 10
    seq = reference[start:start+90]
    if i < 16:
        j = 250-start
        seq = seq[:j] + alt + seq[j+1:]
    records.append((f'dna{i+1}',seq))
for i in range(0, 1100, 50):
    records.append((f'background{i}', reference[i:i+90]))
save('dna.fq',fastq(records))
rna = reference[100:200] + reference[300:400]
records = []
for i in range(0, 121, 5):
    records.append((f'rna{i}',rna[i:i+80]))
save('rna.fq',fastq(records))
# SAM records are intentionally hand-constructed and consistent with reference.
seq1=reference[100:120]; seq2=reference[190:200]+reference[300:310]
sam = '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrToy1\tLN:1200\n@SQ\tSN:chrToy2\tLN:400\n'
sam += 'r2\t0\tchrToy1\t191\t60\t10M100N10M\t*\t0\t0\t'+seq2+'\t'+'I'*20+'\tXS:A:+\n'
sam += 'r1\t0\tchrToy1\t101\t60\t20M\t*\t0\t0\t'+seq1+'\t'+'I'*20+'\n'
sam += 'r3\t4\t*\t0\t0\t*\t*\t0\t0\tAAAAA\tIIIII\n'
save('toy.sam',sam)
vcf = '##fileformat=VCFv4.2\n##contig=<ID=chrToy1,length=1200>\n##FILTER=<ID=LowQual,Description="Low quality teaching record">\n##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tToy\n'
for pos,qual,filter_,dp,gt in [(251,50,'PASS',24,'0/1'),(520,12,'LowQual',4,'1/1')]:
    ref=reference[pos-1]; a=next(c for c in 'ACGT' if c!=ref)
    vcf += f'chrToy1\t{pos}\t.\t{ref}\t{a}\t{qual}\t{filter_}\tDP={dp}\tGT\t{gt}\n'
save('toy.vcf',vcf)
save('counts.tsv','gene\tC1\tC2\tC3\tT1\tT2\tT3\nG01\t10\t12\t8\t30\t36\t24\nG02\t20\t22\t18\t20\t19\t21\nG03\t0\t1\t0\t2\t1\t3\n')
print('Generated artificial training files in demo_data/')
