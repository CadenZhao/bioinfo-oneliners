# bioinfo-oneliners

A curated cheatsheet of genomics command-line one-liners I actually reach for. Copy-paste-able, grouped by tool, biased toward the things you forget the exact flags for at 6pm on a Friday.

> Conventions: `$BAM`, `$FQ`, `$REF`, `$BED` are placeholders. Most commands assume `samtools`, `bcftools`, `bedtools`, `seqkit`, and GNU `awk`/`parallel` are on your `$PATH`.

## Contents

- [FASTQ](#fastq)
- [FASTA](#fasta)
- [SAM / BAM](#sam--bam)
- [VCF](#vcf)
- [BED & intervals](#bed--intervals)
- [awk / text](#awk--text)
- [Parallel & HPC](#parallel--hpc)

## FASTQ

```bash
# Count reads in a (gzipped) FASTQ — fast
echo $(( $(zcat "$FQ" | wc -l) / 4 ))

# Read-length distribution
seqkit fx2tab -nl "$FQ" | awk '{print $2}' | sort -n | uniq -c

# Subsample 10% of reads, reproducibly
seqkit sample -p 0.1 -s 42 "$FQ" -o sub.fq.gz

# Mean read length and total bases
seqkit stats -a "$FQ"
```

## FASTA

```bash
# Lengths of every sequence
seqkit fx2tab -nl "$REF"

# Extract one region (1-based, inclusive)
samtools faidx "$REF" chr1:1000000-1000500

# GC content per sequence
seqkit fx2tab -nlg "$REF"

# Reverse-complement a FASTA
seqkit seq -r -p "$REF" > rc.fa
```

## SAM / BAM

```bash
# Sort, index
samtools sort -@8 -o sorted.bam "$BAM" && samtools index sorted.bam

# Flagstat summary (mapped %, duplicates, etc.)
samtools flagstat "$BAM"

# Keep primary, properly-paired, mapped reads (drop secondary/supplementary)
samtools view -b -f 0x2 -F 0x900 "$BAM" > clean.bam

# Count reads per chromosome
samtools idxstats "$BAM" | awk '{print $1"\t"$3}'

# Mean coverage over a region
samtools depth -r chr1:1-1000000 "$BAM" | awk '{s+=$3} END{print s/NR}'

# Reads at a single position
samtools view "$BAM" chr1:1000000-1000000 | wc -l
```

## VCF

```bash
# Count variants
bcftools view -H "$VCF" | wc -l

# Keep biallelic SNPs that PASS
bcftools view -m2 -M2 -v snps -f PASS "$VCF" -Oz -o snps.vcf.gz

# Filter by depth and quality
bcftools view -e 'INFO/DP<10 || QUAL<30' "$VCF" -Oz -o filt.vcf.gz

# Transition/transversion ratio and other stats
bcftools stats "$VCF" | grep -E '^SN|ts/tv'

# Extract a per-sample genotype table
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "$VCF"
```

## BED & intervals

```bash
# Sort a BED, then merge overlapping intervals
sort -k1,1 -k2,2n "$BED" | bedtools merge -i - > merged.bed

# Intervals in A that overlap B
bedtools intersect -a A.bed -b B.bed -u

# Total bases covered by a BED
awk '{s+=$3-$2} END{print s}' "$BED"

# Closest feature to each interval
bedtools closest -a A.bed -b B.bed -d
```

## awk / text

```bash
# Column sum / mean of column 3
awk '{s+=$3} END{print s, s/NR}' file.tsv

# Keep header, sort the rest by column 2 numerically
awk 'NR==1; NR>1{print | "sort -k2,2n"}' file.tsv

# Histogram of values in column 1
awk '{c[$1]++} END{for (k in c) print k, c[k]}' file.tsv | sort -k2,2nr

# Transpose a small TSV
awk '{for(i=1;i<=NF;i++) a[i,NR]=$i} END{for(i=1;i<=NF;i++){for(j=1;j<=NR;j++) printf "%s%s", a[i,j], (j<NR?"\t":"\n")}}' file.tsv
```

## Parallel & HPC

```bash
# Run a command over every BAM, 4 at a time
ls *.bam | parallel -j4 'samtools index {}'

# Same, capturing per-job logs
parallel -j4 --joblog jobs.log 'samtools flagstat {} > {.}.flagstat' ::: *.bam

# Submit one SLURM job per sample from a sample list
while read s; do sbatch --job-name="$s" run.sh "$s"; done < samples.txt
```

## Contributing

PRs welcome — keep each entry to a real, tested one-liner with a one-line comment explaining what it does. Prefer portable POSIX-ish syntax; note GNU-only flags.

## License

[MIT](LICENSE).
