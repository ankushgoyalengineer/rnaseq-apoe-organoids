# Reproducing an RNA-seq differential expression analysis: APOE4 in human iPSC-derived cerebral organoids

Work in progress. This project independently reproduces the organoid RNA-seq analysis from Meyer et al. (2019), *Cell Reports* 26, 1112–1127 (GEO: [GSE117588](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117588)), first from the authors' count table and then from the raw sequencing reads, and tests how robust the published result is.

## Project map

Each step, the question it answers, and where its files are. ✅ done · 🔄 in progress · ⬜ to do

| # | Step | Question it answers | Files (inputs → outputs) | Status |
|---|---|---|---|---|
| **Weeks 1–2: from the authors' counts** |||||
| 1 | Inspect counts | Is the count table complete and usable? | `data/GSE117588_organoids-gene-counts.tsv.gz`, `metadata/samples.csv` → `notebooks/01_inspect_counts.ipynb` | ✅ |
| 2 | edgeR reproduction | Do I get the published result? | counts, `data/meyer2019_tableS6_organoid_DEGs.xlsx` → `notebooks/02_edger_reproduction.ipynb`, `results/edger_results.csv`, `results/edgeR_dispersion_results.csv`, `images/mds_plot.png`, `images/logfc_comparison.png` | ✅ |
| 3 | DESeq2 check | Does a second method agree, and if not, why? | counts → `notebooks/03_deseq2.ipynb`, `results/deseq2_results.csv`, `results/deseq2_dispersion_results.csv`, `images/edgeR_DESeq2_comparison.png`, `images/logscale_comparison_by_group.png` | ✅ |
| 4 | Benjamini–Hochberg | Do I understand how FDR is calculated? | `results/edger_results.csv` → `notebooks/04_benjamini_hochberg.ipynb` | ✅ |
| **Week 3: from raw reads** |||||
| 5 | Download reads | Are the six runs complete? | `metadata/SRR_Acc_List.txt` → `scripts/download_reads.sh` → FASTQ files (not in repo) | ✅ |
| 6 | Read QC | Is the sequencing good, and what kind of library is it? | FASTQ → `scripts/qc_reads.sh` → `results/fastqc/`, `results/multiqc/multiqc_report.html` | ✅ |
| 7 | Salmon index | Same annotation as the authors (Ensembl 92) | `data/ref/Homo_sapiens.GRCh38.cdna.all.fa.gz`, `data/ref/Homo_sapiens.GRCh38.ncrna.fa.gz` → `scripts/build_salmon_index.sh` → `data/ref/salmon_index_ens92/` | ✅ |
| 8 | Quantification | How many fragments come from each transcript? | FASTQ + index → `scripts/quant_salmon.sh` → `results/salmon/SRR*/` | ✅ |
| 9 | Mapping rates | Do both pipelines count fewer reads from APOE4? | `results/salmon/*/aux_info/meta_info.json` → `notebooks/05_salmon_qc.ipynb`, `results/salmon_qc.csv` | ✅ |
| 10 | Adapter test | Do adapters explain the lower mapping? | SRR7586682 → `scripts/test_trimming.sh` → `results/fastp/`, `results/salmon_trimmed/` | ✅ |
| 11 | Fragment lengths | Are APOE4 fragments shorter? | `results/salmon/*/aux_info/meta_info.json` → `notebooks/05_salmon_qc.ipynb`, `results/salmon_qc.csv` | ✅ |
| 12 | Ribosomal RNA | Do APOE4 libraries keep more rRNA? | `results/salmon/*/quant.sf`, `data/ref/Homo_sapiens.GRCh38.92.gtf.gz`, `data/ref/rdna_U13369.fa` → `scripts/make_rrna_lists.sh`, `scripts/build_rdna_index.sh`, `scripts/quant_rdna.sh` → `results/salmon_rdna/`, `notebooks/05_salmon_qc.ipynb`, `results/salmon_qc.csv` | ✅ |
| 13 | Transcripts → genes | Gene-level counts from Salmon | `quant.sf` + `data/ref/tx2gene_ens92.tsv` (from the index FASTA headers) → `scripts/make_tx2gene.sh`, `notebooks/06_tximport_gene_counts.ipynb`, `results/genes_receiving_duplicate_reads.csv` | ✅ |
| 14 | Compare counts | How closely do Salmon counts match the authors'? | step 13 + `data/GSE117588_organoids-gene-counts.tsv.gz` → `notebooks/07_compare_counts.ipynb` | ✅ |
| 15 | edgeR on Salmon counts | How many published genes hold up? | step 13 → `notebooks/08_edger_salmon.ipynb`, `results/salmon_folded.rds`, `results/edger_salmon_results.csv` | ✅ |
| **Later** |||||
| 16 | Workflow | Can someone rerun it all from a fresh clone? | `scripts/` → Snakemake workflow, tests | not done |
| 17 | Robustness | How much does the result depend on any one sample (e.g. ADR_6)? | counts → `notebooks/09_...` | not done |

## The study

APOE4 is the strongest common genetic risk factor for late-onset Alzheimer's disease. Meyer et al. took an iPSC line carrying APOE4 and gene-edited it to APOE3, the common neutral variant. Because both lines come from the same person, they are isogenic: differences between them should mostly reflect APOE itself rather than different genetic backgrounds. Both lines were grown into cerebral organoids and profiled by RNA sequencing, three samples per genotype.

The authors aligned reads with STAR to GRCh38 (Ensembl release 92), kept genes with at least 1 count per million in at least 3 samples, normalised with TMM, and tested for differential expression with edgeR's likelihood ratio test. They report 5,141 genes at FDR < 0.05 (Table S6).

## Week 1: reproducing the published edgeR result

**Notebooks:** `notebooks/01_inspect_counts.ipynb` (Python) and `notebooks/02_edger_reproduction.ipynb` (R)

### Checking the data first

Before any analysis, I checked the authors' count table:

- 58,395 genes × 6 samples, matching the number of annotated genes stated in the paper
- Ensembl gene IDs with no version suffixes, so they match Table S6 directly
- whole-number counts only, as edgeR requires
- library sizes of 9.1–13.0 million counted fragments per sample
- 23,791 genes (about 41%) with no reads in any sample, as expected for a single tissue type

The count columns use the authors' sample names (ADR_5 to ADR_14), not GEO accessions, and they aren't ordered by genotype. I matched each column to its genotype through the GEO sample titles, recorded in `metadata/samples.csv`, and checked the matching in code rather than relying on column order. An early version of my code matched samples by position, which silently assigned three samples to the wrong group; matching by name fixed it.

### Results

| Checkpoint | Paper | This reproduction |
|---|---|---|
| Genes after filtering | 16,581 | **16,581** |
| Significant genes (FDR < 0.05) | 5,141 | 5,127 |
| Higher in APOE4 | 2,457 | 2,454 |
| Lower in APOE4 | 2,684 | 2,673 |

**Filtering matched exactly,** confirming the data, sample labels and filtering rule were all reproduced correctly.

**Fold changes were identical.** Across all 16,581 genes, my log fold changes and the authors' have a Pearson correlation of 1.000.

![Log fold changes: this reproduction against the published values](images/logfc_comparison.png)

**Significant genes overlapped almost completely.** 5,102 genes were significant in both analyses: 99.2% of the paper's significant genes, and 99.5% of mine. The 64 genes that differ (39 significant only in the paper, 25 only in my analysis) all have FDRs between 0.045 and 0.056 in both analyses. They sit on the 0.05 threshold and tip to one side or the other.

**The likely cause is the software version:** the authors used edgeR 3.20.9 (2017), and I used edgeR 4.10.7. Since fold changes are identical, the small difference must come from p-values, which depend on dispersion estimation, an area that has been updated across edgeR versions. Running the original version would confirm this definitively.

### What the data look like

- **Replicates are consistent:** the biological coefficient of variation is 0.165, meaning replicates typically differ by about 16.5% in expression.
- **The genotypes separate clearly.** In the MDS plot, the first dimension explains 75% of the variation and completely separates APOE4 from APOE3. A second, smaller dimension (9%) separates one APOE3 sample, ADR_6, from the other two, a robustness analysis (planned, not done) would test how much the result depends on it.
- **TMM normalisation factors** range from 0.92 to 1.05, with all APOE4 samples near 1.05 and all APOE3 samples below 1, consistent with the large number of genes that differ between the groups.

![MDS plot of the six samples, coloured by genotype](images/mds_plot.png)

## Week 2: an independent check with DESeq2

**Notebooks:** `notebooks/03_deseq2.ipynb` (R) and 
`notebooks/04_benjamini_hochberg.ipynb` (Python)

Week 1 asked whether I could get the same answer as the authors. Week 2 asks whether the answer holds with a different statistical method. If a result appears with only one tool, it could be a quirk of that tool; if two independent methods agree, it's more likely to be real.

I ran DESeq2 (1.50.2) on exactly the same 16,581 genes as edgeR, so that only the method differs. To keep the gene sets identical, I recalculated the authors' filter (at least 1 count per million in at least 3 samples) and confirmed it gives the same 16,581 genes. I turned off DESeq2's outlier detection and independent filtering, so that every gene receives a result, as in edgeR.

### The two methods mostly agree

| | edgeR (likelihood ratio test) | DESeq2 (Wald test) |
|---|---|---|
| Significant genes (FDR < 0.05) | 5,127 | 4,548 |
| Higher in APOE4 | 2,454 | 2,124 |
| Lower in APOE4 | 2,673 | 2,424 |

- **4,531 genes are significant in both methods:** 99.6% of DESeq2's significant genes, and 88.4% of edgeR's.
- **The two never disagree on direction:** every gene that goes up in one goes up in the other.
- **The disagreement is one-sided:** 596 genes are significant only in edgeR, and just 17 only in DESeq2.

### Finding the cause by elimination

A differential expression analysis has several parts, and a difference in any of them could explain the gap. I checked each in turn:

| Possible cause | Check | Result |
|---|---|---|
| Different genes | Same filtered gene set in both | Identical: **ruled out** |
| Normalisation | DESeq2 size factors against edgeR's TMM-adjusted library sizes, on the same scale | Within 1% for every sample: **ruled out** |
| Fold changes | Correlation of estimated changes, gene by gene | Pearson r = 0.9997: **ruled out** |
| The statistical test | DESeq2 rerun with a likelihood ratio test, like edgeR's | 4,545 genes, against 4,548 with the Wald test: **ruled out** |
| Dispersion (how variable each method thinks each gene is) | Compared directly, below | **The cause** |

![edgeR and DESeq2 fold changes, gene by gene](images/edgeR_DESeq2_comparison.png)

### The genes the methods disagree on

| Group | Genes | Median expression (baseMean) | Median size of change (\|log2FC\|) |
|---|---|---|---|
| Significant in both | 4,531 | 243 | 0.91 |
| edgeR only | 596 | **34** | 0.81 |
| DESeq2 only | 17 | **1,349** | **0.38** |

The genes only edgeR calls significant are **lowly expressed,** about seven times lower than the genes both methods agree on, while their changes are almost as large. The few genes only DESeq2 calls significant are the opposite: highly expressed genes with small changes, which many reads allow to be measured precisely.

### Confirming the cause: dispersion

Both methods model counts with the negative binomial distribution, in which **dispersion** measures how much a gene varies between replicates beyond counting noise. With only three replicates per group, each gene's own estimate is unreliable, so both methods borrow information across genes, pulling each gene towards a trend for genes of similar expression. They do this differently: edgeR pulls genes firmly towards the trend, while DESeq2 leaves genes that look unusually variable at their own, higher estimate.

I compared the two methods' dispersion estimates for every gene:

| Group | Median ratio of dispersions (DESeq2 ÷ edgeR) |
|---|---|
| All genes | 1.08 |
| Significant in both | 1.06 |
| **edgeR only** | **1.97** |
| DESeq2 only | 0.93 |

![Gene-by-gene dispersion estimates from edgeR and DESeq2](images/logscale_comparison_by_group.png)

*Dispersion estimates from edgeR (x) and DESeq2 (y), log scales; the dashed line marks equal estimates. The 596 genes significant only in edgeR (orange) sit mostly above the line: DESeq2 estimates them as about twice as variable, so it is less confident in their changes. The 17 genes significant only in DESeq2 (green) are stable, highly expressed genes where DESeq2 estimates slightly lower variability.*

### Conclusion

The published result is robust to the choice of method: edgeR and DESeq2 agree on the direction of every change, and on more than 99% of DESeq2's significant genes. Where they differ, it is in lowly expressed genes, where the evidence is thinnest and the two methods' different ways of estimating variability lead to different levels of confidence. Neither is simply right: edgeR is more sensitive for low-count genes, and DESeq2 more cautious.

### Benjamini–Hochberg from scratch

To check that I understand how the FDR values above are calculated, I implemented the Benjamini–Hochberg procedure in Python and tested it on a hand-worked example, including the step that keeps adjusted values in a consistent order. Applied to edgeR's 16,581 p-values, it reproduces edgeR's FDR values to within 1.4 × 10⁻¹⁵, essentially exact, and gives the same 5,127 significant genes.

I had planned to also compare PyDESeq2, a Python re-implementation of DESeq2, with the R version. I left it out: it would test a software port rather than the biological result, and R's DESeq2 already answers the question this week asked.

## Week 3: from raw reads to results

**Scripts:** `scripts/download_reads.sh`, `scripts/qc_reads.sh`, `scripts/build_salmon_index.sh`, `scripts/quant_salmon.sh`, `scripts/test_trimming.sh`, `scripts/make_rrna_lists.sh`, `scripts/build_rdna_index.sh`, `scripts/quant_rdna.sh`, `scripts/make_tx2gene.sh`  
**Notebook:** `notebooks/05_salmon_qc.ipynb` (Python), `notebooks/06_tximport_gene_counts.ipynb` (R), `notebooks/07_compare_counts.ipynb`, `notebooks/08_edger_salmon.ipynb` (R)

Weeks 1 and 2 started from the authors' count table and took it on trust. Week 3 rebuilds the counts from the raw sequencing reads, by a different route: the authors aligned reads to the genome with STAR, while I assign them to transcripts with Salmon.

### Raw reads

I downloaded the six runs from the Sequence Read Archive and converted them to paired FASTQ files. For every sample, both files of the pair contain the same number of reads, matching the archive's record.

| Run | Sample | Genotype | Read pairs |
|---|---|---|---|
| SRR7586681 | ADR_11 | APOE4 | 18,874,910 |
| SRR7586682 | ADR_12 | APOE4 | 18,393,055 |
| SRR7586685 | ADR_5 | APOE4 | 17,617,634 |
| SRR7586683 | ADR_13 | APOE3 | 18,599,550 |
| SRR7586684 | ADR_14 | APOE3 | 19,824,338 |
| SRR7586686 | ADR_6 | APOE3 | 17,284,171 |

### Quality control

FastQC and MultiQC on all 12 files:

- **Quality is high:** mean quality is at least Q33.7 at every position of every file, so no quality trimming was needed.
- **Expected RNA-seq patterns:** 56–64% duplicate reads, from highly expressed genes, and uneven base composition in the first ~10 bases, from random priming during library preparation.
- **The library type can be read from the data:** the most overrepresented sequences are reverse complements of 7SL RNA, an abundant small RNA. That points to a stranded library that keeps more than mRNA. The paper's methods confirm it: TruSeq Stranded RNA with Ribo-Zero, which removes ribosomal RNA and keeps the rest of the total RNA.
- **Adapter content splits by genotype:** all three APOE4 samples contain more adapter (6.4–8.6% of reads) than all three APOE3 samples (3.8–4.5%). Adapter appears when a fragment is shorter than the 101-base read, so the APOE4 libraries contain more short fragments.

### Salmon: index and quantification

I built the Salmon index from the Ensembl release 92 transcriptome (cDNA plus non-coding RNA), the same release the authors used, so that differences come from the method rather than the annotation. Of 223,367 transcripts, 14,341 have exactly the same sequence as another and were merged, leaving 209,026 in the index: every transcript is accounted for.

The index has no genome "decoy". Building one needs more memory than the 15 GB available, so a few reads from unannotated regions may be assigned to similar transcripts.

Salmon detected the library type independently as ISR (stranded, read 1 from the opposite strand to the RNA) in all six samples, matching the kit. I ran it with corrections for GC and sequence-start bias, both of which FastQC had flagged.

### The APOE4 libraries count fewer reads, in both pipelines

The fraction of read pairs counted differs by genotype, and not only in my pipeline:

| Sample | Genotype | Salmon: assigned | Authors (STAR): counted |
|---|---|---|---|
| ADR_6 | APOE3 | 86.2% | 68.3% |
| ADR_14 | APOE3 | 83.6% | 65.4% |
| ADR_13 | APOE3 | 83.5% | 64.8% |
| ADR_5 | APOE4 | 75.0% | 58.5% |
| ADR_11 | APOE4 | 72.7% | 55.9% |
| ADR_12 | APOE4 | 66.3% | 49.4% |

- **In both pipelines, every APOE4 sample counts a lower fraction than every APOE3 sample,** and ADR_12 is lowest in both. Two independent routes agree, so the difference lies in the sequenced libraries, not in the quantification tool.
- **Salmon assigns 26–34% more fragments than the authors' pipeline, consistently across samples.** This is expected: Salmon shares reads that match several genes, where gene counting usually discards them. Because the ratio is similar in every sample, it does not create a genotype difference of its own.

### Ruling out adapters

Adapter content and mapping rate rank the samples in the same order, so I tested whether adapters cause the lower mapping. I removed adapters with fastp from ADR_12, the sample with the most adapter, where any effect would be largest, and quantified it again with otherwise identical settings:

| | Before trimming | After trimming | Change |
|---|---|---|---|
| Fragments assigned | 12,190,210 | 12,278,374 | +88,164 (+0.7%) |
| Mapping rate | 66.3% | 67.2% | +0.9 points |

Trimming recovered under 1 point of a 17–20 point gap, so **adapters are not the cause.** This agrees with the authors' pipeline showing the same gap, even though STAR trims unmatched read ends during alignment.

### Fragment lengths

The adapter results suggested that the APOE4 libraries contain more short fragments. Salmon estimates each sample's fragment-length distribution from its read pairs, so this can be measured directly. For all six samples, the estimates come from the reads rather than a default, which the notebook checks in code.

| Sample | Genotype | Mean fragment length (bp) | SD (bp) |
|---|---|---|---|
| ADR_6 | APOE3 | 156.7 | 52.9 |
| ADR_14 | APOE3 | 152.1 | 50.2 |
| ADR_13 | APOE3 | 151.8 | 50.4 |
| ADR_5 | APOE4 | 147.0 | 47.2 |
| ADR_11 | APOE4 | 143.6 | 43.4 |
| ADR_12 | APOE4 | 138.5 | 40.7 |

- **The APOE4 fragments are shorter:** 143.0 bp on average, against 153.5 bp for APOE3, a difference of about 10 bp (7%). The groups don't overlap: the longest APOE4 sample (147.0 bp) is shorter than the shortest APOE3 sample (151.8 bp).
- **The difference also holds within each set of sample names** (ADR_5–6 and ADR_11–14), which may have been processed separately, so it is unlikely to be a simple batch effect.
- **Fragment length ranks the six samples in exactly the same order as mapping rate,** from ADR_6 (longest fragments, highest mapping) to ADR_12 (shortest, lowest).

The shift is modest next to the spread within each sample (SD 41–53 bp), so shorter fragments alone are unlikely to explain the whole mapping gap. Together with the adapter and mapping results, they point to a consistent difference between the APOE4 and APOE3 libraries, possibly in RNA integrity. As with mapping rate, genotype and sample handling cannot be separated in this design.

### Ribosomal RNA

The libraries were made with Ribo-Zero, which removes most ribosomal RNA (rRNA) but never all of it. Leftover rRNA uses up reads, so I checked whether more of it remained in the APOE4 libraries. This needed two parts, because the Ensembl annotation covers only some of the rRNA genes.

**rRNA in the Salmon index.** The Ensembl 92 annotation lists 549 nuclear rRNA transcripts (mostly the small 5S and 5.8S rRNAs) and the two mitochondrial rRNAs, all of which Salmon has already quantified. I summed their reads in each sample, matching transcript IDs after removing version suffixes, and checked that the IDs were found (509 nuclear rRNA transcripts in every sample; the rest were merged with identical copies when the index was built).

- **Mitochondrial rRNA does not differ:** 8.5% of fragments in APOE3 and 8.4% in APOE4 on average, with overlapping ranges (7.7–10.0% and 7.1–9.6%).
- **Nuclear 5S and 5.8S rRNA is negligible:** under 0.03% of fragments in every sample.

Dividing by all fragments, not only those Salmon assigned, matters here: because APOE4 libraries have fewer assigned fragments, dividing by assigned fragments makes their mitochondrial rRNA look higher (11.8% against 10.1%) when it is not.

**rRNA missing from the index.** The large 18S and 28S rRNAs, which make up most rRNA, are not in the GRCh38 annotation, because their repeated genes are not fully assembled in the reference genome. Reads from them cannot be counted by the main Salmon run. To measure them, I quantified all reads against a separate index of the complete human rDNA repeating unit (GenBank U13369, 43 kb, containing 18S, 5.8S and 28S). In every sample the reads matched in the same orientation as the rest of the library (ISR), as expected for genuine rRNA transcripts.

| Sample | Genotype | 18S/28S rRNA (% of fragments) | Main mapping rate |
|---|---|---|---|
| ADR_6 | APOE3 | 2.7% | 86.2% |
| ADR_14 | APOE3 | 5.6% | 83.6% |
| ADR_13 | APOE3 | 6.7% | 83.5% |
| ADR_5 | APOE4 | 5.3% | 75.0% |
| ADR_11 | APOE4 | 8.9% | 72.7% |
| ADR_12 | APOE4 | 11.0% | 66.3% |

- **APOE4 libraries keep more 18S/28S rRNA on average:** 8.4% against 5.0%, and ADR_12, the sample with the lowest mapping rate, has the most.
- **The groups overlap,** unlike for fragment length and mapping rate: ADR_5 (APOE4) falls within the APOE3 range, although its mapping rate is low.
- **rRNA can explain only part of the gap.** The mean mapping rates differ by 13 points (84.4% against 71.3%), and the rRNA difference is 3.4 points, so even if every one of these reads had gone uncounted in the main run, leftover rRNA would account for about a quarter of the gap at most, and none of it for ADR_5.

Two limits apply. The rDNA reference includes the 30 kb intergenic spacer, which is not made into rRNA and contains repetitive sequence, so a few non-rRNA reads may match it; this affects every sample alike. And I did not check whether these reads were unassigned in the main run or assigned to other transcripts.

### What this means

The APOE4 libraries differ from the APOE3 libraries in several technical ways at once: fewer reads counted, in both pipelines; more adapter and shorter fragments; and somewhat more leftover 18S/28S rRNA. Adapters do not cause the lower mapping, and rRNA explains only part of it. The rest most likely comes from reads outside the annotated transcripts, such as intronic reads from unspliced RNA, which a transcriptome index cannot see; I did not test this further.

Normalisation corrects for overall differences in the number of reads counted, so a lower mapping rate alone does not bias the comparison. It would matter if the missing reads came unevenly from particular kinds of genes. Because the differences line up with genotype, technical and biological causes cannot be fully separated in this design, with one cell line per genotype and three samples each. The sections below test whether the gene-level results hold up regardless.

### Gene-level counts

Salmon counts fragments per transcript, but the analysis compares genes. I summed transcripts to genes with tximport, keeping the original counts (`countsFromAbundance = "no"`) and the transcript lengths for use later in edgeR.

The transcript-to-gene table comes from the headers of the index FASTA files, not from the GTF annotation: the GTF leaves out 20,720 transcripts on alternative loci that are in the index, and every quantified transcript needs a gene. All 209,026 quantified transcripts were found in the table. The result is 59,693 genes × 6 samples, and each sample's gene counts add up to the fragments Salmon assigned.

**Comparison with the authors' genes**

| | Genes |
|---|---|
| In both | 56,482 |
| Only in the authors' table | 1,913 |
| Only in mine | 3,211 |

- **Only in the authors' table:** 1,067 of these genes have no transcripts in the index FASTA, so Salmon could never count them. The other 846 lost every one of their transcripts (1,332 in total) when the index was built, because each had exactly the same sequence as a transcript of another gene; I confirmed this against Salmon's list of merged duplicates.
- **Where those reads go:** to the genes that own the retained copies, 710 genes in all. 479 of them are only in my table (alternative-locus genes; see below), and 231 are also in the authors' table. Those 231 can show higher counts than in the authors' table, because they also receive reads that the authors' pipeline gave to other genes. In practice only 6 of them are expressed, at about eight times the authors' counts, so the effect on the comparison is small. They are listed in `results/genes_receiving_duplicate_reads.csv`.
- **Only in mine:** these genes hold 1.2–1.6% of fragments per sample, with no clear split by genotype (APOE4 1.34–1.56%, APOE3 1.21–1.45%), so they should not bias the comparison. All of them are genes on alternative haplotypes (confirmed in the comparison below).

### Comparing counts gene by gene

Across the 56,482 genes in both tables, my Salmon counts are 25–33% higher in total, but the typical gene differs by only about 5%. The excess is concentrated: 20 genes account for 68% of it. Two mechanisms explain the large differences. First, multi-copy small RNAs (7SL, 7SK, RPPH1, RMRP) and genes with many pseudogenes, whose reads map to several places: the authors' pipeline discards such reads, Salmon shares them out. Second, genes with copies on alternative haplotypes, mostly in the MHC on chromosome 6: my index includes those copies, which have their own gene IDs, so their reads were counted under different IDs. All 3,211 genes found only in my table are alternative-locus genes.

### Differential expression from Salmon counts

Before testing, I added alternative-locus counts to the primary gene with the same symbol where the match was unique (2,303 genes; 908 dropped, holding 0.08% of reads). edgeR with the authors' filter and test, plus tximport length offsets, finds 5,920 significant genes against 5,141 published.

| | Published (my reproduction) | From Salmon counts |
|---|---|---|
| Significant (FDR < 0.05) | 5,127 | 5,920 |
| Higher in APOE4 | 2,454 | 2,589 |
| Lower in APOE4 | 2,673 | 3,331 |

- **81.1% of the published genes hold up:** 4,158 of 5,127 are significant in both, and 4,151 of them change in the same direction.
- **Fold changes agree closely:** r = 0.94 across 15,648 genes, against r = 1.000 when using the authors' own counts.
- **Disagreements are mostly borderline:** lost genes have a median Salmon FDR of 0.15 and are lowly expressed; new genes had a median published FDR of 0.145. Seven genes change direction; I did not investigate them.

## Conclusion

The published APOE4 result is largely robust. Reproduced from the authors' counts, it matches almost exactly; tested with a second method, the two agree on the direction of every gene; and rebuilt from raw reads with a different quantification method, 81% of the published genes hold up, with disagreements concentrated in borderline, lowly expressed genes. The APOE4 libraries do differ technically from the APOE3 libraries (fewer reads counted, shorter fragments, more leftover rRNA), and with one cell line per genotype these differences cannot be fully separated from genotype.

The project is complete. A workflow (step 16) and a robustness analysis (step 17) were planned but not done.

## Data

The data are not included in this repository. To reproduce the analysis:

**From the authors' count table (Weeks 1–2):** download into `data/`

- `GSE117588_organoids-gene-counts.tsv.gz`, the authors' count table, from the [GEO page](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117588)
- Table S6 from the paper's supplementary materials, saved as `meyer2019_tableS6_organoid_DEGs.xlsx`

**From the raw reads (Week 3):** run the scripts in order from the repository root, in the conda environment:

1. `scripts/download_reads.sh`: the six runs from SRA (about 17 GB compressed)
2. `scripts/qc_reads.sh`: FastQC and MultiQC
3. `scripts/build_salmon_index.sh`: downloads Ensembl 92 and builds the index
4. `scripts/quant_salmon.sh`: quantifies all six samples
5. `scripts/test_trimming.sh`: the adapter test on SRR7586682
6. `scripts/make_rrna_lists.sh`: lists of rRNA transcript IDs from the Ensembl 92 annotation
7. `scripts/build_rdna_index.sh`: downloads the human rDNA repeat (GenBank U13369) and builds a Salmon index of it
8. `scripts/quant_rdna.sh`: quantifies all six samples against the rDNA index
9. `scripts/make_tx2gene.sh`: transcript-to-gene table from the index FASTA headers

Sample information is in `metadata/samples.csv`.

## Software

- **R:** edgeR 4.10.7, DESeq2 1.50.2, tximport 1.38.2, readxl
- **Python:** pandas, numpy
- **Command line:** SRA Toolkit 3.4.1, FastQC 0.13.0, MultiQC 1.35, Salmon 2.12.0, fastp 1.3.6, pigz

Environments are managed with conda.

## Reference

Meyer K, et al. (2019). REST and neural gene network dysregulation in iPSC models of Alzheimer's disease. *Cell Reports* 26, 1112–1127. https://doi.org/10.1016/j.celrep.2019.01.023

AI tools were used for code review and debugging.