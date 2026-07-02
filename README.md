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
- [GTF / GFF & annotation](#gtf--gff--annotation)
- [Single-cell & scATAC](#single-cell--scatac)
- [R quickies](#r-quickies)
- [Python (scanpy / pysam)](#python-scanpy--pysam)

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

## GTF / GFF & annotation

```bash
# Count genes in a GTF
awk -F'\t' '$3=="gene"' "$GTF" | wc -l

# All unique gene names (GENCODE/Ensembl-style attributes)
grep -oP 'gene_name "\K[^"]+' "$GTF" | sort -u

# GTF exons -> BED (0-based, half-open)
awk -F'\t' '$3=="exon"{print $1"\t"$4-1"\t"$5}' "$GTF" | sort -k1,1 -k2,2n

# Total exonic bp for one gene
awk -F'\t' -v g='MYH7' '$3=="exon" && $0 ~ "gene_name \""g"\""{s+=$5-$4+1} END{print s}' "$GTF"
```

## Single-cell & scATAC

```bash
# Number of cell barcodes in a 10x output
zcat barcodes.tsv.gz | wc -l

# Matrix Market header: features, cells, nonzeros
zcat matrix.mtx.gz | sed -n '3p'

# scATAC fragments per barcode, top 20 (fragments.tsv: chrom start end barcode count)
zcat fragments.tsv.gz | awk '{print $4}' | sort | uniq -c | sort -k1,1nr | head -20

# Index a bgzipped fragments file, then pull one locus fast
tabix -p bed fragments.tsv.gz && tabix fragments.tsv.gz chr1:1000000-1100000 | wc -l

# Count unique barcodes seen in a fragments file
zcat fragments.tsv.gz | cut -f4 | sort -u | wc -l
```

## R quickies

```bash
# Fast read + summary + dimensions of a big TSV
Rscript -e 'x <- data.table::fread("data.tsv"); print(summary(x)); cat("dim:", dim(x), "\n")'

# Quick histogram straight to PNG (no interactive session)
Rscript -e 'v <- scan("vals.txt"); png("hist.png"); hist(v, breaks=50); dev.off()'

# BH-adjust a column of p-values; how many pass 0.05?
Rscript -e 'p <- scan("pvals.txt"); cat(sum(p.adjust(p, "BH") < 0.05), "of", length(p), "\n")'
```

## Python (scanpy / pysam)

```bash
# Shape of an .h5ad without loading it fully (backed mode)
python -c 'import anndata as ad; print(ad.read_h5ad("x.h5ad", backed="r").shape)'

# Peek an AnnData: object summary + obs columns
python -c 'import scanpy as sc; a = sc.read_h5ad("x.h5ad"); print(a); print(list(a.obs.columns))'

# Count reads in a BAM region with pysam
python -c 'import pysam; print(pysam.AlignmentFile("in.bam").count(contig="chr1", start=0, end=1_000_000))'

# Mean total counts per cell from an h5ad
python -c 'import scanpy as sc, numpy as np; a = sc.read_h5ad("x.h5ad"); print(np.asarray(a.X.sum(1)).mean())'
```

## Contributing

PRs welcome — keep each entry to a real, tested one-liner with a one-line comment explaining what it does. Prefer portable POSIX-ish syntax; note GNU-only flags.

## License

[MIT](LICENSE).
