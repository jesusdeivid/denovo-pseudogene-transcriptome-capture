# De novo identification of candidate transcribed pseudogenes in Costaceae

A transcriptome-based bioinformatics pipeline for identifying candidate transcribed pseudogenes from Trinity assemblies and paired-end RNA-seq reads, without requiring a reference genome for the focal species. The workflow integrates protein homology, coding disruptions, read-level support, transcript abundance, alternative assembly corroboration and complementary molecular evolutionary evidence.

The workflow was applied to six Costaceae transcriptomes. This README describes the implemented modular workflow rather than the originally proposed Snakemake/SLURM design.


## 1. Scope and interpretation

| Question | What the pipeline can establish |
|---|---|
| Is an assembled RNA sequence homologous to a protein and disrupted in its homologous coding region? | Candidate evidence from alignments and read support. |
| Is the sequence transcribed? | RNA-seq support and abundance estimates, subject to mapping ambiguity. |
| Has selective constraint relaxed specifically in the candidate lineage? | Not established by pairwise dN/dS; evolutionary estimates are complementary. |
| Is the candidate a processed, duplicated or unitary pseudogene? | Not established without genomic context. |
| How many distinct pseudogene loci exist? | Not inferable from transcript counts or Trinity gene groups. |
| Is the disruption fixed in the species? | Not inferable from a single RNA-seq library per species. |

The output is a catalogue of **candidate transcribed pseudogenes**, not a definitive genomic pseudogene annotation. Complete ORFs, Trinity gene groups and potential parental sequences are operational proxies, not proof of function, locus identity or ancestry.

## 2. Project organization and inputs

```text
pseudogene_denovo/
├── config/
│   ├── config.yaml
│   ├── samples.tsv
│   └── codeml_pairwise.ctl
├── assemblies/                 # <species>_Trinity.fasta
├── raw/                        # paired-end FASTQ files
├── refs/                       # reference sequences and databases
├── scripts/
│   ├── 01_qc_reads.sh
│   ├── 02_assembly_qc.sh
│   ├── 03_transdecoder_parents.sh
│   ├── 04_homology_screen.sh
│   ├── 04_prepare_pairs.py
│   ├── 04_exonerate_pairs.py
│   ├── detect_disruptions.py
│   ├── 05_map_quant.sh
│   ├── validate_disruptions.py
│   ├── expression_evidence.py
│   ├── 06a_second_assembly.sh
│   ├── 06b_assembly_corroboration.sh
│   ├── 07a_select_candidates.sh
│   ├── 07b_search_parents.sh
│   ├── assign_parent.py
│   ├── 07c_prepare_coding_pairs.py
│   ├── 07d_macse_codeml.py
│   ├── 08a_second_assembly_sites.py
│   ├── 08b_coding_context.py
│   ├── 08c_integrate_evidence.py
│   ├── classify_candidates.py
│   └── lib/seqio.py
├── logs/
└── results/
```

Inputs include the original Trinity assemblies, paired-end raw reads, sample metadata, Swiss-Prot proteins (`refs/uniprot_sprot.fasta`), external reference proteins (`refs/outgroup_proteome.fasta`) and CDSs (`refs/outgroup_cds.fasta`), Pfam profiles, UniVec and a BUSCO lineage dataset. Reference paths are specified in the configuration. Record database releases, accessions, download dates and checksums with the archived analysis.

Study identifiers (retained exactly as used in the analysis): `congestiflorus`, `pulverulentus`, `subsessilis`, `juruanus`, `speciosus`, `strobilaceus`. These are computational labels; consult the study sample metadata for taxonomic names and accession numbers.

## 3. Environment and execution

The analysis was run using modular Bash and Python scripts in a Linux Conda environment (`pg_workflow`), with species-level execution, log files and stage-specific checkpoints. Snakemake and SLURM are not required by this implementation.

Required tools include fastp, Rcorrector, FastQC/MultiQC, SeqKit, Trinity utilities, BUSCO, TransDecoder (5.7.1), HMMER, DIAMOND, BLAST+, Exonerate, Bowtie2, SAMtools, Salmon (1.10.0), rnaSPAdes, MACSE (2.07, Java), PAML/codeml (4.10.9), Python 3, pysam, PyYAML, NumPy, Biopython and pyfaidx. Record the exact versions of the remaining tools from the original execution environment; do not substitute current releases for historical versions in the provenance record.

```bash
conda activate pg_workflow
mkdir -p logs results
conda list --explicit > environment-explicit.txt
conda env export > environment.yml
```

Run commands from the project root. Complete each dependency before starting the next stage. In particular, generate all six complete-ORF proteomes before the cross-species homology screen. Check logs and output files before relying on checkpoint markers. Checkpoints do not automatically detect changed inputs or parameters.

The commands below illustrate confirmed interfaces and the original early-stage entry points. Consult the actual scripts (`--help` for Python scripts) for the precise invocation of any local wrappers; this README is not an automated runner.

## 4. Stage 01 — Read preprocessing

Quality trimming uses fastp (minimum length 50 nt, quality threshold 20, 30% maximum unqualified bases, 4-nt trimming window and mean window quality 20). Rcorrector provides a separate k-mer-corrected read set. Quality reports are generated with FastQC/MultiQC.

```bash
bash scripts/01_qc_reads.sh "$SP" "$SM" "$R1" "$R2" 16
```

Two read sets are retained under `results/01_reads/<species>/<sample>/`:

- `*.clean.fq.gz`: trimmed, uncorrected reads for readback and abundance estimation.
- `*.final.fq.gz`: corrected reads for alternative assembly.

Error correction may remove genuine low-frequency variants or disabling mutations. Using uncorrected reads for validation avoids making correction a prerequisite for detecting those mutations. The study uses **one library per species** (`readback.min_libraries: 1`), not two independent biological replicates.

## 5. Stage 02 — Assembly quality and vector screening

```bash
bash scripts/02_assembly_qc.sh "$SP" "assemblies/${SP}_Trinity.fasta" 16
```

Assembly statistics and BUSCO completeness provide quality context. UniVec matches are recorded in `results/02_asmqc/<species>/<species>.vector_hits.ids`. A vector match is a cautionary flag, not proof of contamination; flagged candidates are assigned to the unresolved category during final classification.

The original Trinity transcripts are retained for screening rather than collapsing highly similar sequences beforehand. Clustering could remove recently duplicated or highly similar candidate copies. Trinity gene groups are not equivalent to genomic loci.

## 6. Stage 03 — Complete-ORF reference proteomes

```bash
bash scripts/03_transdecoder_parents.sh "$SP" "assemblies/${SP}_Trinity.fasta" 16
```

TransDecoder predicts ORFs using Swiss-Prot homology and Pfam domain evidence, retaining the single best complete ORF per eligible transcript. Outputs include `<species>.parents.faa` and `<species>.parents.cds` under `results/03_orfs/<species>/`.

These sequences provide potential intact homologues. TransDecoder is not used as the initial pseudogene detector: a disrupted transcript may still contain a shorter complete ORF. All original transcripts remain eligible for the initial homology screen; complete ORFs are considered explicitly during final classification.

## 7. Stage 04 — Homology screening and preliminary disruption detection

For each focal species, the protein reference database combines Swiss-Prot, external reference proteins and complete-ORF proteins from the other five species. Identical protein sequences are deduplicated. Excluding focal-species proteins from this screen allows detection without requiring an expressed same-species parent; it does not establish unitary pseudogene origin.

```bash
bash scripts/04_homology_screen.sh "$SP" "assemblies/${SP}_Trinity.fasta" 16
```

| Tool | Role | Key settings |
|---|---|---|
| DIAMOND BLASTX | Initial protein homology screen | E-value 1e-10; frameshift penalty 15; ultra-sensitive; up to 25 targets |
| TBLASTN | Locate stops and candidate frame changes | E-value 1e-10; `-seg no -comp_based_stats 2`; up to 50 targets |
| Exonerate protein2dna | Refine selected protein–transcript pairs | Frameshift penalty -9; percent 60; bestn 1 |

The initial alignment filter retains at least 80 aligned amino acids; subsequent homology screening uses protein coverage ≥50% **or** ≥80 aligned amino acids. Up to three selected protein homologues per transcript are used for Exonerate refinement. Initial disruption calls are produced by `detect_disruptions.py` from TBLASTN alignments:

- Premature stops: internal stop symbols with at least 15 aligned residues on either side.
- Potential frameshifts: neighboring protein alignment blocks on the same strand but in different frames, with protein-coordinate separation from -10 to 30 residues and a transcript interval no greater than 60 nt.
- Technical flags: homopolymers longer than five bases, local maximum base fraction above 0.60 and proximity to transcript boundaries (less than 45 nt).
- Terminal truncation is recorded separately and is not sufficient evidence of an internal disabling mutation.

Coordinates are zero-based, half-open on the original transcript. Preliminary frame-change calls are not definitive; Stage 08b reassesses coding context and corrects coordinate handling, including reverse-strand events.

Key outputs: `results/04_homology/<species>/` (candidate FASTA, TBLASTN, Exonerate vulgar alignments) and `results/09_disruptions/<species>.{hits,disruptions}.tsv`. TBLASTN files may be archived as `<species>.tblastn.tsv.tar.gz`, containing `<species>.tblastn.tsv`.

## 8. Stage 05 — Readback and transcript abundance

```bash
bash scripts/05_map_quant.sh "$SP" 16
mkdir -p results/09_disruptions/unique

tail -n +2 "results/09_disruptions/${SP}.disruptions.tsv" \
  | cut -f2,5,6,7,8 | LC_ALL=C sort -S 2G -u \
  > "results/09_disruptions/unique/${SP}.sites.tsv"

python scripts/validate_disruptions.py \
  --sites "results/09_disruptions/unique/${SP}.sites.tsv" \
  --species "$SP" --bam "$BAM" --config config/config.yaml \
  --out "results/09_disruptions/${SP}.readback.tsv"

python scripts/expression_evidence.py \
  --salmon-dirs "$SALMON_DIR" \
  --sites "results/09_disruptions/unique/${SP}.sites.tsv" \
  --config config/config.yaml \
  --out "results/09_disruptions/${SP}.expression.tsv"
```

Set `BAM` to the indexed primary alignment BAM and `SALMON_DIR` to the corresponding Salmon quantification directory generated by Stage 05. The site file is headerless: transcript, type, start0, end0, strand.

Bowtie2 maps trimmed, uncorrected reads to the **complete** Trinity assembly (`--sensitive --no-mixed --no-discordant --no-unal -X 800`). Primary alignments are retained with SAMtools (`-F 0x904 -q 1`). BAMs require an index and MD tags. The validator excludes secondary, supplementary, unmapped and QC-failed reads.

| Metric | Requirement |
|---|---|
| Mean depth at the site | ≥20 |
| Supporting reads | ≥10, spanning the entire site and both 25-nt anchors without mismatches or indels |
| Base quality | ≥20 |
| Mapping quality | ≥1 |
| Core discordance fraction | ≤0.10 among informative spanning reads |
| Coverage ratio | ≤3 between mean depths in upstream and downstream 100-nt windows |
| Libraries passing | ≥1 |

The validator also records supporting fragment names, but the pass threshold uses reads. Discordance is not necessarily restoration of an intact ORF. Anchored support verifies local sequence agreement, not unique attribution to a pseudogene locus. MAPQ ≥1 does not guarantee unique mapping.

Salmon uses `--keepDuplicates` at indexing and `--validateMappings --seqBias --gcBias --dumpEq` with 100 bootstraps for quantification. Candidates must have TPM ≥0.5 and a positive lower 2.5th percentile of the bootstrap distribution of estimated read counts. Bootstrap uncertainty is not biological replication or proof of unique transcript origin.

## 9. Stage 06 — Alternative assembly corroboration

```bash
bash scripts/06a_second_assembly.sh "$SP" 16 200
bash scripts/06b_assembly_corroboration.sh "$SP" 16
```

rnaSPAdes reassembles the corrected reads. Candidate transcripts are compared with its contigs using MEGABLAST (E-value 1e-50, identity ≥99.5%). The alignment output includes query and subject aligned sequences, allowing exact site comparisons in Stage 08a.

A second assembly is computational corroboration using the same underlying RNA-seq data, not independent biological validation. Absence of a matching contig does not establish that the original transcript is erroneous.

## 10. Stage 07 — Potential parental assignment and evolutionary evidence

```bash
bash scripts/07a_select_candidates.sh "$SP"
bash scripts/07b_search_parents.sh "$SP" 25
```

Stage 07a intersects transcripts with at least one passing readback site and passing expression evidence. Stage 07b searches these prioritized transcripts against complete-ORF CDSs from the same species using BLASTN (E-value 1e-10, word size 11, initial identity ≥65%, up to 100 targets).

```bash
D="results/07_dnds/$SP"
P="results/03_orfs/$SP"
python scripts/assign_parent.py \
  --species "$SP" --candidates "$D/${SP}.candidates.fasta" \
  --blastn "$D/${SP}.cand_vs_parents.blastn.tsv" \
  --parents "$P/${SP}.parents.faa" --parent-cds "$P/${SP}.parents.cds" \
  --config config/config.yaml --prefix "$D/$SP"

python scripts/07c_prepare_coding_pairs.py \
  --assignment "$D/${SP}.parent_assignment.tsv" \
  --sites "$D/${SP}.validated_sites.tsv" \
  --candidates "$D/${SP}.candidates.fasta" \
  --parent-cds "$P/${SP}.parents.cds" --parent-pep "$P/${SP}.parents.faa" \
  --outdir "$D"
```

Potential parental pairs are evaluated using the best qualifying single BLASTN alignment, requiring nucleotide identity of 75–98.5%, parental CDS coverage ≥70%, alignment length ≥150 nt and distinct Trinity gene groups. Complete ORFs in the candidate or its Trinity gene group and high-identity qualifying matches are recorded as conflicts. An eligible parent is a potential homologue, not an established ancestral copy.

For eligible pairs, Stage 07c extracts the oriented candidate alignment region, checks parental CDS translation, and requires at least one validated disruption within the region on the same strand. Stage 07d (`07d_macse_codeml.py`) aligns the region and parental CDS with MACSE (`alignSequences`, genetic code 1), exports the alignment with disruptive codons masked, removes invalid codons and estimates pairwise dN, dS and ω using codeml (`runmode = -2`, `CodonFreq = 2`, `cleandata = 0`). At least 50 valid codons are required.

Estimates with dS >2 are flagged as potentially saturated; zero dS and unsuccessful estimates are not positive evidence. For usable estimates, ω ≥0.35 is recorded as complementary evidence. Neither a successful estimate nor this threshold is mandatory for category A or B. Pairwise ω cannot isolate selection on the disrupted lineage.

Outputs include `parent_assignment.tsv`, `coding_pairs.tsv`, `coding_sites.tsv` and `<species>.dnds.tsv` within the species-specific Stage 07 directory. Run the final Stage 07d script using its documented CLI; the original `07_codon_dnds.sh` wrapper is not the implemented workflow.

## 11. Stage 08 — Site-level reassessment, integration and classification

### 08a — Exact alternative assembly support

```bash
python scripts/08a_second_assembly_sites.py --species "$SP" --config config/config.yaml
```

MEGABLAST alignments are evaluated at each validated site, requiring exact agreement across the site and 25-nt flanks in a qualifying alignment (≥99.5% identity). Statuses distinguish `SITE_CONFIRMED`, `SITE_MIXED`, `SITE_CONFLICT`, `SITE_FLANK_MISMATCH`, `SITE_NOT_COVERED` and `NO_SECOND_ASM_HIT`. A conflict indicates sequence disagreement, not necessarily restoration of coding capacity.

### 08b — Coding-context reassessment

`08b_coding_context.py` reassesses TBLASTN events within the prioritized transcript set, corrects frame-change coordinate handling, checks internal stop context and integrates available Exonerate and MACSE evidence. Corrected or newly identified site coordinates are re-evaluated with the readback and alternative assembly criteria. Internal coding stops and corroborated frameshifts can provide qualifying coding evidence; suggestive frame changes alone do not suffice. MACSE corroboration may involve a different potential homologue and is not proof of identical parental assignment.

### 08c — Evidence integration

`08c_integrate_evidence.py` combines site-level coding evidence, readback, alternative assembly, expression, potential parental assignment, evolutionary estimates and vector flags into `results/10_classified/pseudogenes_evidence_master.tsv`. The table contains one row per prioritized transcript. Use the final script interfaces for Stages 08b and 08c; the initial classifier's multi-file interface is obsolete.

### 08d — Final classification

```bash
python scripts/classify_candidates.py --config config/config.yaml \
  --master results/10_classified/pseudogenes_evidence_master.tsv
```

| Criterion | Conservative A/B | Expanded A/B |
|---|---|---|
| Expression and supported internal coding disruption | Required | Required |
| At least one qualifying site without technical flags | Required | Required |
| No vector hit | Required | Required |
| No complete ORF in candidate or same Trinity gene group | Required | Required |
| No flagged high-identity potential allelic/isoform match | Required | Required |
| No recorded conflict at supported second-assembly sites | Required | Required |
| Eligible same-species potential parent | Required | Optional |
| Valid ω ≥0.35 | Complementary | Complementary |
| Exact alternative assembly corroboration of a clean supported site | Required for A | Required for A |

**A:** all applicable core criteria and exact alternative assembly corroboration. **B:** all applicable core criteria without qualifying alternative assembly corroboration. **C:** expressed but unresolved due to insufficient or conflicting evidence. **Reject:** expression criterion failed. Category C is not a confirmed false-positive class. The conservative A+B set is a subset of the expanded A+B set. The expanded strategy is the primary discovery set; the conservative strategy evaluates sensitivity to same-species parental eligibility.

## 12. Study results and expected output counts

| Screening stage | Transcripts |
|---|---:|
| Initial potential disruptions | 599,282 |
| Read-supported preliminary disruptions | 59,527 |
| Readback and expression prioritized set | 41,161 |
| Supported coding context after reassessment | 30,997 |
| Supported coding context without technical flags | 30,958 |
| Supported coding context with alternative assembly corroboration | 19,690 |

| Species ID | Prioritized | Conservative A | Conservative B | Expanded A | Expanded B |
|---|---:|---:|---:|---:|---:|
| congestiflorus | 7,635 | 292 | 342 | 1,275 | 771 |
| pulverulentus | 7,189 | 360 | 364 | 1,106 | 756 |
| subsessilis | 8,583 | 299 | 321 | 1,417 | 770 |
| juruanus | 8,772 | 339 | 351 | 1,129 | 726 |
| speciosus | 3,818 | 32 | 24 | 285 | 276 |
| strobilaceus | 5,164 | 128 | 190 | 535 | 616 |
| **Total** | **41,161** | **1,450** | **1,592** | **5,747** | **3,915** |

The conservative strategy recovered 3,042 A+B candidates (7.39% of prioritized transcripts), and the expanded strategy recovered 9,662 (23.47%). The remaining 38,119 and 31,499 transcripts, respectively, were unresolved. No prioritized transcripts failed expression at final classification.

Of 4,224 pairs eligible for evolutionary analysis, 2,395 passed coding-region preparation and were analyzed; 2,280 yielded nonsaturated estimates and 115 were flagged for dS >2. Of the 2,280 usable estimates, 1,118 had ω ≥0.35. These counts describe the evolutionary screening subset, not necessarily the final A+B candidates.

## 13. Output files and data dictionary

| Output | Contents |
|---|---|
| `results/09_disruptions/<species>.disruptions.tsv` | Preliminary site calls |
| `results/09_disruptions/<species>.readback.tsv` | Read support per site |
| `results/09_disruptions/<species>.expression.tsv` | Abundance and bootstrap evidence |
| `results/07_dnds/<species>/<species>.parent_assignment.tsv` | Potential parental assignment and conflicts |
| `results/07_dnds/<species>/<species>.dnds.tsv` | Pairwise evolutionary estimates |
| `results/10_classified/<species>/<species>.second_asm_sites.tsv` | Alternative assembly site evidence |
| `results/10_classified/<species>/<species>.coding_context.tsv` | Reassessed coding events and supporting evidence |
| `results/10_classified/pseudogenes_evidence_master.tsv` | Integrated evidence for all prioritized transcripts |
| `results/10_classified/final/pseudogenes_classified.tsv` | Master table with final tiers and reasons |
| `results/10_classified/final/classification_summary.tsv` | Counts by species, strategy and tier |
| `results/10_classified/final/classification_reasons.tsv` | Nonexclusive reasons for unresolved/rejected status |
| `results/10_classified/final/<species>/` | IDs for all tiers; FASTA for A, B and AB in each strategy |

Selected master-table fields:

| Field | Meaning |
|---|---|
| `coding_supported` | At least one qualifying read-supported coding disruption |
| `coding_clean` | At least one supported coding disruption without technical flags |
| `coding_second_asm` | Supported coding disruption corroborated by alternative assembly |
| `coding_clean_second_asm` | Clean supported disruption corroborated by alternative assembly |
| `self_orf_intact` | Complete predicted ORF in the candidate |
| `same_trinity_gene_intact` | Complete ORF in the same Trinity gene group, as flagged by parental assignment |
| `any_too_similar_hit` | Qualifying high-identity match flagged as a potential allele or isoform |
| `dnds_eligible` | Meets potential parental eligibility criteria |
| `omega_support` | Usable pairwise ω meeting the complementary threshold |
| `vector_hit` | UniVec-associated sequence match |
| `n_conflicting_sites` | Number of recorded conflicting supported sites |
| `tier_conservative`, `tier_expanded` | Final classifications |
| `reason_conservative`, `reason_expanded` | Classification rationale |

Site-level coordinates are zero-based and half-open; strand is recorded separately. Missing evolutionary estimates should not be interpreted as zero. Reason counts can overlap.

## 14. Potential artifacts and limitations

| Potential issue | Evidence used to assess it | Remaining limitation |
|---|---|---|
| Sequencing or assembly error | Anchored reads, depth, discordance | Similar copies can contribute ambiguous reads |
| Fragmented assembly | Internal coding context and aligned flanks | Partial transcription can conceal genuine disruptions |
| Graph artifact or chimera | Coverage continuity and alternative assembly | Both assemblies use the same RNA-seq data |
| Retained intron or nonproductive isoform | Coverage and complete-ORF conflicts | Cannot exclude without genomic/splicing evidence |
| Allelic variation or recent duplication | High-identity parental matches | Genuine recent pseudogenes may be excluded |
| Vector-associated sequence | UniVec flag | A match is not definitive contamination |
| Homopolymers and low complexity | Site-level flags | Genuine disruptions may be excluded |
| Functional paralogues | Coding context, ORF screening, complementary ω | Function and lineage-specific selection are not established |

Other limitations include a single library per species, dependence on assembly completeness and expression in the sampled tissue, lack of mandatory uniquely diagnostic reads, and reassessment restricted to the initially prioritized set. Candidate counts cannot be interpreted directly as genomic pseudogene abundance or species-specific pseudogenization rates. No claim is made that these controls eliminate all false positives.

## 15. Reproducibility and quality checks

Archive the exact executed scripts, YAML, sample metadata, codeml template, software versions, reference releases, checksums and final output tables. Some settings are implemented directly in scripts; changing YAML alone does not necessarily alter every criterion or invalidate checkpoints. Preserve original outputs before rerunning with changed settings.

For long-running stages, use local background execution if appropriate, for example:

```bash
nohup python -u scripts/classify_candidates.py --config config/config.yaml \
  > logs/08d_classification.log 2>&1 < /dev/null &
```

Check `results/10_classified/final/CLASSIFICATION_OK`, inspect the log and verify that the classified table contains 41,161 data rows for the study inputs. Confirm that the conservative AB IDs are a subset of expanded AB IDs for each species. Inspect representative coding sites using the indexed BAM and original Trinity FASTA (e.g., `samtools tview`), checking strand, coordinates, coverage and read agreement. Such inspection is recommended before publication; it is not claimed here as a completed validation exercise.

rnaSPAdes is particularly memory-intensive (the study used a 200 GB memory setting). TBLASTN, Exonerate and MACSE/codeml can be computationally expensive. Adjust concurrency to available resources and retain intermediate outputs needed for site-level auditing.

## 16. Extensions not included in the completed discovery workflow

Cross-species orthogroup assignment of candidate pseudogenes, inference of shared versus independent disabling mutations, functional annotation of final candidates and genomic locus validation are downstream analyses, not requirements of the implemented classification. Shared orthogroup membership or a similar disruption alone does not prove a shared ancestral pseudogenization event.

## 17. References and citation

- Buchfink et al. (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods* 18:366–368.
- Camacho et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics* 10:421.
- Slater and Birney (2005). Automated generation of heuristics for biological sequence comparison. *BMC Bioinformatics* 6:31.
- Langmead and Salzberg (2012). Fast gapped-read alignment with Bowtie 2. *Nature Methods* 9:357–359.
- Patro et al. (2017). Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods* 14:417–419.
- Song and Florea (2015). Rcorrector: efficient and accurate error correction for Illumina RNA-seq data. *GigaScience* 4:48.
- Bushmanova et al. (2019). rnaSPAdes: a de novo transcriptome assembler and its application to RNA-Seq data. *GigaScience* 8:giz100.
- Ranwez et al. (2018). MACSE v2: toolkit for the alignment of coding sequences accounting for frameshifts and stop codons. *Molecular Biology and Evolution* 35:2582–2584.
- Yang (2007). PAML 4: phylogenetic analysis by maximum likelihood. *Molecular Biology and Evolution* 24:1586–1591.

When using this workflow, cite the associated study and the archived release of the code once their bibliographic identifiers are available.
