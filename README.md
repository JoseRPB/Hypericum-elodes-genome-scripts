# Hypericum-elodes-genome-scripts

## Plot pacbio HiFi raw reads quality with NanoPlot 1.46.2 and quality thresholds

NanoPlot 1.46.2
```
conda activate nanoplot

READS=DKM_DG_AACE_1_EA103928.BC2092.hifi-reads.fastq.gz
basename=${READS%%.fastq.gz}

NanoPlot -t 8 -o DKM_DG_AACE_1_EA103928.BC2092.hifi-reads.nanoplot --fastq $READS

chopper -l 10000 -q 20 -i $READS > $basename.10k20q.fastq.gz

NanoPlot -t 8 -o $basename.10k20q.nanoplot --fastq $basename.10k20q.fastq.gz

```

## Jellyfish of pacbio HiFi filtered reads and GenomeScope2

```
module load jellyfish/2.3.0 

PBHIFI=DKM_DG_AACE_1_EA103928.BC2092.hifi-reads.10k20q.fastq

jellyfish count -C -m 21 -s 1000000000 -t 8 $PBHIFI -o DKM_DG_AACE_1_EA103928.BC2092_PBHIFI_10k20q_21.jf

jellyfish histo -t 8 DKM_DG_AACE_1_EA103928.BC2092_PBHIFI_10k20q_21.jf > DKM_DG_AACE_1_EA103928.BC2092_PBHIFI_10k20q_21.histo
```

## Assembly of the reads using Hifiasm

### Run Hifiasm 0.25.0-r726 in HiC mode

```
GM=DKM_DG_AACE_1_EA103928.BC2092.hifi-reads.10k20q.fastq
OUT=/03_ctg_assemblies/hifiasm_10k_20q_nomnic
OMNIC=/01.RawData/BAI4666-OmniC-1233/BAI4666-OmniC-1233_MKDL250012906-1A_233MYYLT4_L3_1.fq.gz
OMNIC2=/01.RawData/BAI4666-OmniC-1233/BAI4666-OmniC-1233_MKDL250012906-1A_233MYYLT4_L3_2.fq.gz

hifiasm -o $OUT/H_elodes_hfiasm_10k20q_OMNIC.asm -t 32 --h1 $OMNIC --h2 $OMNIC2 $GM

awk '/^S/{print ">"$2;print $3}' H_elodes_hfiasm_OMNIC.asm.hic.hap1.p_ctg.gfa > H_elodes_hfiasm_10k20q.contigs_OMNIC.fasta                                                                                

```
## Scaffolding of the hap1 contigs with YAHS v1.2.2 

First, we mapped the OmniC reads against the hap1 contigs following the arima pipeline with parameters by default.
https://github.com/ArimaGenomics/mapping_pipeline/blob/master/arima_mapping_pipeline.sh (Arima Genomics Mapping Pipeline 07/26/2023)

After that, the alignment file found in the REP_DIR variable directory was used as input for YAHS

```
YAHS=/yahs
OUT=H_elodes_hfiasmOMNIC_10k20q.yahs
CONTIGS=H_elodes_hfiasm_10k20q.contigs_OMNIC.fasta
BAM=./dedup_files_yahs/helodes_hifi_omnic_10k20q_yahs_rep1.bam

samtools faidx $CONTIGS

$YAHS -o $OUT $CONTIGS $BAM
```
The scaffolding process resulted in an assembly of 676 scaffolds.

## Rapid manual curation with Pretext

We mapped the OmniC reads against the YAHS scaffolding assembly following the arima pipeline with parameters by default like in the previous step.
https://github.com/ArimaGenomics/mapping_pipeline/blob/master/arima_mapping_pipeline.sh (Arima Genomics Mapping Pipeline 07/26/2023).

Manual curation was performed in PretextViewAi Version 1.0.5

Create Pretextmap with PretextMap Version 0.0.9

```
samtools view -h helodes_hifi_omnic_10k20q_yahs_rep1.bam | PretextMap -o 10k20q_yahs_map.Pretextt --sortby length --sortorder descend --mapq 10

```
Add coverage information to Pretext map:

```
module load minimap2/2.28

ASSEMBLY=H_elodes_hfiasmOMNIC_10k20q.yahs_scaffolds_final.fa
READS=DKM_DG_AACE_1_EA103928.BC2092.hifi-reads.10k20q.fastq
ALNGPREFIX=h_elodes_final

minimap2 -t 32 -o $ALNGPREFIX.sam -ax map-hifi $ASSEMBLY $READS

samtools view -F 4 -@ 32 -b -o $ALNGPREFIX.bam $ALNGPREFIX.sam
samtools sort -o $ALNGPREFIX.sorted.bam $ALNGPREFIX.bam
samtools index $ALNGPREFIX.sorted.bam

module load bedtools/2.31.0

bedtools genomecov -ibam h_elodes_final.sorted.bam -bg > h_elodes_final.sorted.bedgraph

PretextGraph -i 10k20q_yahs_map.Pretextt -n coverage < h_elodes_final.sorted.bedgraph

```

```
Add gaps information to Pretext map:

./seqtk cutN -gp10000000 -n1 H_elodes_hfiasmOMNIC_10k20q.yahs_scaffolds_final.fa > H_elodes_Ns.bed

awk 'BEGIN{OFS="\t"}{print $0,1}' H_elodes_Ns.bed  > helodes_Ns_clean.bed

PretextGraph -i 10k20q_yahs_map.Pretextt -n gap < helodes_Ns_clean.bed
```

After the manual curation finished,the assembly, consisting of 630 scaffolds, was generated with Pretextt-to-asm script (https://github.com/sanger-tol/curation-resources) using the agp file from Pretextt and the uncurated assembly.  

## Decontamination with FCS, tiara and Blobtools 

The assembly was subsequently subjected to a decontamination pipeline. 

First, contaminant sequences were identified using FCS v0.5.5, leading to the removal of 27 scaffolds. 
```
module load singularity/4.3.3

INGENOME=He_hfi_OM_10k20q.yahs_Pretext.fa
gxdb=databases/gxdb

python3 fcs.py --image fcs-gx.sif screen genome --fasta $INGENOME --out-dir ./gx_out/ --gx-db $gxdb --tax-id 673926 
python3 fcs.py --image fcs-gx.sif clean genome -i $INGENOME --action-report ./gx_out/He_hfi_OM_10k20q.yahs_Pretext.673926.fcs_gx_report.txt --output He_hfi_OM_10k20q.yahs_Pretext_fcs.fa --contam-fasta-out contam.fasta
```
The filtered assembly was then analyzed with Tiara v1.0.3, retaining a total of 140 sequences classified as Eukarya. 
```
conda activate tiara-env

INPUT=He_hfi_OM_10k20q.yahs_Pretext_fcs.fa

tiara -i $INPUT -o He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara.fa --tf all -t 32 -p 0.65 0.60 --probabilities

```
Finally, BlobTools v1.1.1 was used for taxonomic assessment and the removal of an additional 18 contaminant sequences. The final curated assembly consisted of 122 scaffolds.
```
ASSEMBLY=He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara.fa
ALNGPREFIX=He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara
diamond blastx --query $ASSEMBLY --max-target-seqs 1 --sensitive --threads 32 --db $DBASES/reference_proteomes.dmnd --tmpdir $TMP --evalue 1e-25 --outfmt 6 --out $ALNGPREFIX.dmdblastx.swp.fmt6.out
sed -r 's/sp\|//' He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara.dmdblastx.swp.fmt6.out | sed -r 's/\|\w+//' > He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara.dmdblastx.swp.fmt6.clean.out
blobtools taxify -f He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara.dmdblastx.swp.fmt6.clean.out -m /databases/reference_proteomes_nodups.taxid_map -s 0 -t 2

module load minimap2/2.28

DBASES=databases
ASSEMBLY=eukarya_He_hfi_OM_10k20q.yahs_Pretext_fcs.fa
READS=DKM_DG_AACE_1_EA103928.BC2092.hifi-reads.10k20q.fastq
ALNGPREFIX=He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara

minimap2 -t 32 -o $ALNGPREFIX.sam -ax map-hifi $ASSEMBLY $READS

samtools view -F 4 -@ 32 -b -o $ALNGPREFIX.bam $ALNGPREFIX.sam

samtools sort -o $ALNGPREFIX.sorted.bam $ALNGPREFIX.bam

samtools index $ALNGPREFIX.sorted.bam

blobtools create -i He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara.fa -b He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara.sorted.bam -t He_hfi_OM_10k20q.yahs_Pretext_fcs_tiara.dmdblastx.swp.fmt6.clean.taxified.out -o helodes_blobplot --names names.dmp --nodes nodes.dmp
blobtools view -i helodes_blobplot.blobDB.json -o helodes_blobplot.out
blobtools plot -i helodes_blobplot.blobDB.json -o helodes10k20qOmniChifiasm_blobplot.blobtools.plot

```

## K-mer spectra of the final assembly

```
./best_k.sh 500000000

meryl k=19 count output HE02p.1.curated.meryl DKM_DG_AACE_1_EA103928.BC2092.hifi-reads.10k20q.fastq

merqury.sh HE02p.1.curated.meryl HE02p.1.curated.fa HE02p.out
```

## Repeat annotation

The annotation of the repeats was performed using earlGrey version 7.3.0.

```
GENOME=HE02p.1.curated.fa

earlGrey -g $GENOME -s hypelodes -o ./earlGreyOutputs -t 32 -d yes -e yes
```

## Genome annotation

The annotation of CDS and other genomic elements was performed with the pipeline BRAKER4 v0.5.0-beta. 
The annotation was performed using RNA from 4 different tissue samples and the Viridiplantae partition of OrthoDB v12 hosted by the University of Greifswald (https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/). The module for the functional annotation with FANTASIA was enabled.

```
module load singularity/3.9.7
module load cudacompat/13.2-595.91.07

TMPDIR_BRAKER= 2_helodes_genome/16_braker/tmp
mkdir -p "$TMPDIR_BRAKER"

export SINGULARITY_TMPDIR="$TMPDIR_BRAKER"
export SINGULARITY_CACHEDIR="$TMPDIR_BRAKER/.singularity_cache"
mkdir -p "$SINGULARITY_CACHEDIR"

snakemake \
    --snakefile programs/BRAKER4/Snakefile \
    --executor slurm \
    --default-resources slurm_partition=long mem_mb=120000 slurm_account= tmpdir="'$TMPDIR_BRAKER'" \
    --cores 48 \
    --jobs 48 \
    --use-singularity \
    --singularity-prefix .singularity_cache \
    --singularity-args "-B /mnt -B /scratch -B /home -B $TMPDIR_BRAKER" \
    --latency-wait 120 \
    --restart-times 3
```
```
cat config.ini
; BRAKER4 configuration template.
; Copy this file to config.ini in your working directory and adjust the values.
;
; Comments must start at the beginning of a line (# or ;).
; Inline comments after a value are also accepted by BRAKER4, but some
; third-party INI parsers do not support them, so this template keeps comments
; on separate lines for maximum compatibility.
;
; Every key in [PARAMS] and [SLURM_ARGS] can also be overridden at runtime via
; an environment variable named BRAKER4_<KEY_UPPER>, e.g.:
;   export BRAKER4_MAX_RUNTIME=240
; Environment variables win over values set in this file.
; The path to the config file itself can be overridden with:
;   export BRAKER4_CONFIG=/path/to/another.ini

[paths]
samples_file = ./samples.csv
augustus_config_path = augustus_config
busco_download_path = ./busco_downloads
compleasm_download_path = ./databases/compleasm_downloads
rfam_cm = ./programs/BRAKER4/shared_data/rfam/Rfam.cm          ; required when run_ncrna = 1
rfam_clanin = ./programs/BRAKER4/shared_data/rfam/Rfam.clanin  ; required when run_ncrna = 1
; rfam_path = /path/to/rfam           ; legacy alternative: directory containing both files

[containers]
; All container images default to their docker:// URIs (see Snakefile for the
; exact defaults) and are pulled on first use. Only set a key here to override
; the default — e.g. to pin a different tag or use a pre-downloaded SIF file:
;   braker3_image = /path/to/braker3_v3.0.10.sif
;   braker3_image = docker://teambraker/braker3:devel
;
braker3_image = ./programs/BRAKER4/containers/braker3_v3.1.1.sif
minimap2_image = ./programs/BRAKER4/containers/minimap-minisplice_v0.1.sif
minisplice_image = ./programs/BRAKER4/containers/minimap-minisplice_v0.1.sif
red_image = ./programs/BRAKER4/containers/red_2018.09.10.sif
gffcompare_image = ./programs/BRAKER4/containers/gffcompare_0.12.6.sif
agat_image = ./programs/BRAKER4/containers/agat_1.4.1.sif
pybarrnap_image = ./programs/BRAKER4/containers/pybarrnap_0.5.1.sif
busco_image = ./programs/BRAKER4/containers/busco_v6.1.0_cv2.sif
omark_image = ./programs/BRAKER4/containers/omark_0.4.1.sif
tetools_image = ./programs/BRAKER4/containers/tetools_latest.sif
varus_image = ./programs/BRAKER4/containers/varus_0.0.6.sif
trnascan_image = ./programs/BRAKER4/containers/trnascan_2.0.12.sif
feelnc_image = ./programs/BRAKER4/containers/feelnc_0.2.sif
infernal_image = ./programs/BRAKER4/containers/infernal_1.1.5.sif

[PARAMS]
; Set to 1 for fungal genomes (GeneMark uses branch point model).
fungus = 0
; Skip contigs shorter than this length (bp).
min_contig = 10000
; Maximum intergenic region length for GeneMark.
; LEAVE THIS COMMENTED OUT on real genomes — GeneMark chooses an appropriate value automatically.
; Only uncomment for tiny test genomes (e.g. gm_max_intergenic = 10000).
; gm_max_intergenic = 10000
; Set to 1 to enable VARUS auto-download of RNA-Seq from SRA.
use_varus = 0
; Set to 1 to skip AUGUSTUS parameter optimization (saves time on large genomes).
skip_optimize_augustus = 0
; Set to 1 to disable single-exon training-gene downsampling.
skip_single_exon_downsampling = 0
; Poisson lambda for single-exon downsampling (lower = more aggressive).
downsampling_lambda = 2
; Set to 1 to use /dev/shm for temp files (faster I/O on systems with large RAM).
use_dev_shm = 0
; Set to 0 to exclude BUSCO CDSpart hints from the AUGUSTUS hintsfile
; (compleasm still runs for completeness assessment).
use_compleasm_hints = 1
; Set to 1 to skip the full BUSCO pipeline (slower than compleasm).
skip_busco = 0
; Set to 1 to run OMArk (requires LUCA.h5 database, ~8.8 GB; see [OMARK] below).
run_omark = 1
; Genetic code table (1 = standard, 6 = ciliate). Applies to ES/ET/EP modes only.
translation_table = 1
; GC donor splice site probability for GeneMark (ES/EP modes).
gc_donor = 0.001
; Non-canonical splice sites passed to AUGUSTUS (comma-separated).
allow_hinted_splicesites = gcag,atac
; Genome chunk size (bp) for parallel AUGUSTUS prediction.
augustus_chunksize = 3000000
; Overlap (bp) between adjacent AUGUSTUS chunks.
augustus_overlap = 500000
; Set to 1 to annotate ncRNAs (tRNA, snoRNA, miRNA, lncRNA).
run_ncrna = 1
; Set to 0 to disable the rescue of dropped BUSCO genes after TSEBRA merge.
run_best_by_compleasm = 1
; Repeat masking engine: "repeatmasker" (default) or "red" (faster, less detailed).
masking_tool = repeatmasker
; Set to 1 to score splice sites with minisplice before minimap2 (IsoSeq mode only).
use_minisplice = 0
; Set to 1 to keep all intermediate files (useful for debugging, uses extra disk).
no_cleanup = 1

[fantasia]
; Optional functional annotation with FANTASIA-Lite. GPU-only (validated on A100).
; OFF by default. Set enable = 1 and fill in the paths below to activate.
enable = 1
; Pull the container image with:
;   singularity pull fantasia_lite.sif docker://katharinahoff/fantasia_for_brain:lite.v1.0.0
sif = ./programs/BRAKER4/containers/fantasia_lite.sif
hf_cache_dir = ./programs/BRAKER4/huggingface_cache
; Download the lookup bundle from https://zenodo.org/records/17720428 (fantasia_lite_data_folder.zip)
; and extract it; set lookup_dir to the extracted directory.
lookup_dir = ./programs/BRAKER4/fantasia/data/lookup
partition = medium
gpus = a100:1
mem_mb = 25000
cpus_per_task = 32
max_runtime = 1440
min_score = 0.5
;additional_params =

[OMARK]
; OMAmer database path (required when run_omark = 1 in [PARAMS]).
omamer_db = ./databases/OMARK_db/LUCA.h5
; Directory containing taxdump.tar.gz for offline ete3 initialisation.
; Required on HPC clusters where compute nodes have no internet access.
; Auto-detected from shared_data/ete_taxa/ if not set.
; ete_taxa_path = /path/to/shared_data/ete_taxa

[SLURM_ARGS]
; These settings are used only when running with --executor slurm.
; Adjust to match your cluster's available resources.
cpus_per_task = 48
; Total node memory in MB.
mem_of_node = 120000
; Maximum walltime in minutes (default: 72 hours).
max_runtime = 5760
; Set to 1 to omit --mem from all sbatch submissions (for clusters that do
; not enforce memory accounting). When 1, mem_mb is set to 0 for all rules,
; which causes the snakemake-executor-plugin-slurm to skip the --mem flag.
; skip_mem_request = 0
```

## Reference index, chromosome sizes, and windows

The FASTA file was indexed with `samtools faidx`. The first two columns of the index contain sequence name and sequence length. GNU Awk retained the ten chromosomes of interest and produced a BEDTools genome-size file. The following versions were used: Samtools 1.24, BEDTools 2.31.1, GNU Awk 5.2.1, GNU coreutils sort 9.4, Circos 0.69-10.

```bash
samtools faidx results_cds_repeats_gc_bedtools/inputs/genome.fa

awk -F '\t' '$1 ~ /^SUPER_([1-9]|10)$/ {print $1 "\t" $2}' \
  results_cds_repeats_gc_bedtools/inputs/genome.fa.fai \
  > results_cds_repeats_gc_bedtools/metadata/main_chromosomes.genome

bedtools makewindows \
  -g results_cds_repeats_gc_bedtools/metadata/main_chromosomes.genome \
  -w 100000 \
  > results_cds_repeats_gc_bedtools/metadata/windows.bed
```

### CDS coverage

GFF coordinates are one-based and closed. Therefore, the start coordinate was converted to BED format by subtracting one (`$4 - 1`), while the end coordinate was retained unchanged. Only entries whose feature type (`$3`) was `CDS` were selected. Intervals were sorted and merged before coverage calculation; this prevents overlapping or adjacent CDS intervals from being counted more than once.

```bash
awk 'BEGIN {OFS="\t"} $0 !~ /^#/ && $1 ~ /^SUPER_([1-9]|10)$/ && $3 == "CDS" {print $1, $4 - 1, $5}' \
  results_cds_repeats_gc_bedtools/inputs/braker.gff3 \
  | bedtools sort -i - \
  | bedtools merge -i - \
  > results_cds_repeats_gc_bedtools/metadata/cds_merged.bed

"bedtools" coverage \
  -a results_cds_repeats_gc_bedtools/metadata/windows.bed \
  -b results_cds_repeats_gc_bedtools/metadata/cds_merged.bed \
  > results_cds_repeats_gc_bedtools/metadata/cds_coverage_raw.tsv
```

For each window, the seventh output column of `bedtools coverage` is the fraction of bases covered. It was multiplied by 100 to generate the CDS-coverage percentage track.

```bash
awk 'BEGIN {OFS="\t"; print "# chrom start end value"} {printf "%s\t%d\t%d\t%.3f\n", $1, $2 + 1, $3, 100 * $7}' \
  results_cds_repeats_gc_bedtools/metadata/cds_coverage_raw.tsv \
  > results_cds_repeats_gc_bedtools/tracks/cds_coverage_percent.txt
```

The start coordinate was increased by one when writing the Circos track so that the output uses one-based, inclusive coordinates.

### Repeat coverage

All valid, non-comment GFF records in `hypelodes.filteredRepeats.gff` were considered repeat intervals. As for CDSs, intervals were restricted to the ten main chromosomes, converted to BED coordinates, sorted, and merged before coverage was calculated.

```bash
awk 'BEGIN {OFS="\t"} $0 !~ /^#/ && NF >= 5 && $1 ~ /^SUPER_([1-9]|10)$/ {print $1, $4 - 1, $5}' \
  results_cds_repeats_gc_bedtools/inputs/repeats.gff \
  | bedtools sort -i - \
  | bedtools merge -i - \
  > results_cds_repeats_gc_bedtools/metadata/repeats_merged.bed

bedtools coverage \
  -a results_cds_repeats_gc_bedtools/metadata/windows.bed \
  -b results_cds_repeats_gc_bedtools/metadata/repeats_merged.bed \
  > results_cds_repeats_gc_bedtools/metadata/repeats_coverage_raw.tsv

awk 'BEGIN {OFS="\t"; print "# chrom start end value"} {printf "%s\t%d\t%d\t%.3f\n", $1, $2 + 1, $3, 100 * $7}' \
  results_cds_repeats_gc_bedtools/metadata/repeats_coverage_raw.tsv \
  > results_cds_repeats_gc_bedtools/tracks/repeat_density.txt
```

This track is the percentage of each 100-kb window covered by non-redundant repeat intervals.

### GC content

`bedtools nuc` was used to obtain nucleotide counts for each window. GC content was calculated from the reported A, C, G, and T counts; Ns and other ambiguous bases were excluded from the denominator.

```bash
bedtools nuc \
  -fi results_cds_repeats_gc_bedtools/inputs/genome.fa \
  -bed results_cds_repeats_gc_bedtools/metadata/windows.bed \
  > results_cds_repeats_gc_bedtools/metadata/gc_nuc_raw.tsv

awk 'BEGIN {OFS="\t"; print "# chrom start end value"} !/^#/ {denominator=$6 + $7 + $8 + $9; value=(denominator ? 100 * ($7 + $8) / denominator : 0); printf "%s\t%d\t%d\t%.3f\n", $1, $2 + 1, $3, value}' \
  results_cds_repeats_gc_bedtools/metadata/gc_nuc_raw.tsv \
  > results_cds_repeats_gc_bedtools/tracks/gc_content.txt
```

In BEDTools `nuc` output, columns 6–9 are the counts of A, C, G, and T, respectively. Thus, GC content was calculated as `100 × (C + G) / (A + C + G + T)`.
