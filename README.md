# ShufflonFinder

<p align="center">
  <img src="shufflon_pipeline.png" alt="shufflonfinder pipeline overview" width="100%"/>
</p>

Annotate shufflons in bacterial genomes and plasmids. A shufflon is a set of DNA segments that one site-specific recombinase inverts independently or in groups; the segments are delimited by short recognition sites that share a conserved core. ShufflonFinder searches predicted proteins for site-specific recombinases, looks in the DNA around each recombinase gene for a short exact motif that recurs in both orientations, reports every copy as a strand-aware recognition site, and calls a shufflon when the sites are arranged as invertible segments next to the recombinase gene and the motif belongs to a known family of recombination sites (the `sfx` sites of Rci). Two arrangements are recognised:

```
paired       >--seg--<>--seg--<>--seg--<      + S - J + S - J + S -      IncI plasmids (R64, TP114)
convergent   >--seg-->--seg--<--seg--<        + S + S - S -              Rci-type shufflons outside IncI plasmids
```

(`>` and `<` are sites in the two orientations, `S` a segment, `J` two sites back to back.) Each locus is written as a GFF window with a gene-organisation plot. With `--novel-cores`, loci with the same arrangement and any other motif are also reported, as candidates.

The pipeline also lists inverted-repeat pairs, found with EMBOSS `einverted`, that lie next to a recombinase gene without being part of a shufflon ("inverton-like" windows). These are unverified candidates; see [Interpreting the two categories](#interpreting-the-two-categories).


## How it works

1. **Prokka** annotates raw genome FASTAs to produce protein sequences (.faa), gene coordinates (.gff) and contigs (.fna). Skipped when you supply pre-annotated inputs.

2. **HMM search** runs `hmmsearch` for each bundled profile against each sample's proteins. The profiles model tyrosine and serine site-specific recombinases (integrases, invertases, resolvases). Hits at or above `--bitscore` are kept; a protein matching several profiles gives one entry listing all of them.

3. **Flanking extraction** maps each hit protein to its coordinates through the GFF and extracts the gene plus `--flank-bp` (default 5 kb) on each side.

4. **Inverted repeat detection** runs `einverted` at two thresholds (51 and 75) on each flanking region *and on its reverse complement*, pools the hits with coordinate-based deduplication, and computes percent identity between arms. Both orientations are searched because `einverted` does not report the same repeats for a sequence and its reverse complement. Coordinates are translated back to the contig. These pairs are used only for the inverton-like category and for display; the shufflon call does not depend on them.

5. **Recognition sites.** In each flanking region, every exact motif of at least `--min-core-length` bp (default 10) that occurs at least `--min-sites` times (default 3), in both orientations, with consecutive copies no more than `--max-segment-length` apart (default 2.5 kb), is extended for as long as all copies agree. The result is the core, and its copies are the candidate sites. Copies are followed beyond the flanking region for as long as the next one is within `--max-segment-length`.

6. **Shufflon call.** A cluster of sites is called when it meets the conditions listed under [Shufflon call](#shufflon-call): the sites are arranged as invertible segments, the motif is too long and too frequent in the locus to be a chance repeat, it is not a repeat family dispersed over the contig, a recombinase gene lies directly beside the site array, and the core is of a known site family (or `--novel-cores` is given).

7. **GFF generation and merging** adds `hmm_hit`, `inverted_repeat` and `recognition_site` features to the annotation GFF.

8. **Window extraction.**

   * **Shufflon-like**: one window per called cluster of recognition sites, with the adjacent recombinase gene.
   * **Inverton-like**: inverted-repeat pairs that are not inside a called shufflon and have at least one complete pair within 2000 bp of an HMM-hit CDS.

   Each window GFF carries `inverted_repeat`, `recognition_site`, `hmm_hit` and `CDS` features; shufflon-like windows also carry `invertible_segment` features.

9. **Plots.** One PNG and one SVG per window: recognition sites (black) and inverted repeats (one colour per pair) above the gene line, CDS and recombinase on it, invertible segments below.

10. **KOfamscan on IR-overlapping CDS** (optional, `--ko-profiles-dir`) extracts the proteins of CDS that overlap an inverted repeat or recognition site in any window and runs KOfamscan on them. The proteins of all samples of a run are searched in one `exec_annotation` call and the results are written per sample (see [KOfamscan](#kofamscan)).


## Prerequisites

[Conda](https://docs.conda.io/en/latest/) or [mamba](https://mamba.readthedocs.io/).

External tools (installed by `environment.yml`):

- [Prokka](https://github.com/tseemann/prokka) >= 1.14
- [HMMER](http://hmmer.org/) >= 3.3
- [EMBOSS](http://emboss.sourceforge.net/) >= 6.6 (provides `einverted`)

Optional: [KOfamscan](https://github.com/takaram/kofam_scan) (`exec_annotation`), only for `--ko-profiles-dir`.

Python >= 3.10 with Biopython >= 1.80, pandas >= 1.5, matplotlib >= 3.5 and [dna_features_viewer](https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer) >= 3.1.


## Installation

```bash
git clone https://github.com/marshomics/shufflonfinder.git
cd shufflonfinder

conda env create -f environment.yml
conda activate shufflonfinder
```

`environment.yml` installs the conda packages, the pip packages and shufflonfinder itself (`pip install -e .`). Check the installation:

```bash
shufflonfinder --help
prokka --version
hmmsearch -h | head -2
einverted -version
python -m pytest tests        # needs: pip install pytest
```

The 33 HMM profiles ship with the package in `shufflonfinder/hmms/`.

### KOfamscan setup (optional)

```bash
conda install -c conda-forge -c bioconda kofamscan

mkdir ko_profiles && cd ko_profiles
wget https://www.genome.jp/ftp/db/kofam/profiles.tar.gz
wget https://www.genome.jp/ftp/db/kofam/ko_list.gz
tar xzf profiles.tar.gz && gunzip ko_list.gz
ls        # -> ko_list  profiles/
```

Then pass `--ko-profiles-dir ko_profiles/`.


## Quick start

```bash
# Single genome or plasmid
shufflonfinder --input-fasta my_genome.fna --outdir results/

# Directory of genomes, 8 threads per tool
shufflonfinder --input-fasta genomes/ --outdir results/ --cpus 8

# Complete circular replicons (plasmids, closed chromosomes)
shufflonfinder --input-fasta plasmids/ --outdir results/ --circular

# Pre-annotated samples (skip Prokka)
shufflonfinder --sample-sheet samples.tsv --outdir results/

# With KO annotation of IR-overlapping CDS
shufflonfinder --input-fasta genomes/ --outdir results/ --ko-profiles-dir ko_profiles/

# The same, assigning KOs at 75% of the KOfam score thresholds
shufflonfinder --input-fasta genomes/ --outdir results/ --ko-profiles-dir ko_profiles/ --ko-threshold-scale 0.75
```


## Usage

### From genome FASTAs

Pass one FASTA file or a directory. Recognised extensions: `.fasta`, `.fa`, `.fna`, each optionally `.gz`. The sample ID is the file name without the extension and must be unique.

Prokka is run with `--compliant`, which renames contigs to `gnl|Prokka|<tag>_<n>` and drops contigs shorter than 200 bp. Output coordinates refer to the renamed contigs; the summary tables carry the input name in `contig_original`, and the full mapping is written to `01_prokka/<sample_id>.contig_names.tsv`.

With `--skip-prokka`, files `<name>.faa` and `<name>.gff` must sit next to each `<name>.<ext>` FASTA.

### From pre-annotated samples

Provide a tab-separated sample sheet:

```
sample_id	fna_path	faa_path	gff_path
genome_001	/data/genome_001.fna	/data/genome_001.faa	/data/genome_001.gff
genome_002	/data/genome_002.fna	/data/genome_002.faa	/data/genome_002.gff
```

Requirements for the annotation files:

- protein IDs in the `.faa` equal the `ID=` attribute of the corresponding `CDS` rows in the `.gff`;
- contig names in the `.gff` equal those in the `.fna`;
- the `.gff` may or may not contain an embedded `##FASTA` section (the `.fna` is used when it does not).

Contig names need not be unique across samples.

### Custom HMM profiles

```bash
shufflonfinder --input-fasta genomes/ --hmm-dir /path/to/my_hmms/ --outdir results/
```

The directory can contain `.hmm` or `.hmm.gz` files, one profile per file. File names must not contain `__`.


## Options

```
--input-fasta PATH        Genome FASTA file or directory (mutually exclusive with --sample-sheet)
--sample-sheet PATH       TSV with columns: sample_id, fna_path, faa_path, gff_path
--outdir PATH             Output directory (required)
--hmm-dir PATH            Directory of .hmm/.hmm.gz profiles (default: bundled profiles)
--cpus INT                Threads per tool invocation (default: 4)
--bitscore FLOAT          Minimum HMM bitscore to keep a hit (default: 25.0)
--flank-bp INT            DNA searched on each side of a hit protein, bp (default: 5000)
--circular                Treat every input sequence as a circular replicon when calling recognition sites

Shufflon call
--min-sites INT           Minimum number of distinct recognition sites (default: 3)
--min-core-length INT     Minimum length of the exact core shared by the sites, bp (default: 10)
--max-segment-length INT  Maximum distance between consecutive sites of a locus, bp (default: 2500)
--max-chance FLOAT        Maximum chance expectation of a site cluster (default: 1e-4)
--max-recombinase-distance INT
                          Maximum distance between the site array and the recombinase gene beside it, bp (default: 1000)
--novel-cores             Also call loci whose core is not of a known site family (at least 4 distinct sites); candidates

Inverted-repeat pairs (inverton-like windows and display only)
--window-size INT         Distance for grouping IR pairs and attaching HMM hits to a window (default: 3000)
--min-ir-arm-length INT   Minimum IR arm length, bp (default: 13)
--max-ir-arm-length INT   Maximum IR arm length reported, bp (default: 35)
--min-ir-identity FLOAT   Minimum percent identity between IR arms (default: 85.0)
--min-ir-pairs INT        Minimum IR pairs for nearby pairs to be grouped as one cluster (default: 2)
--cluster-distance INT    Maximum gap between IR pairs chained into one cluster (default: 1000)
--min-ir-density FLOAT    Minimum IR pairs per kilobase in a cluster (default: 1.0)

--skip-prokka             Use <name>.faa / <name>.gff next to each input FASTA instead of running Prokka
--ko-profiles-dir PATH    KOfamscan profile directory (must contain profiles/ and ko_list)
--ko-threshold-scale FLOAT
                          Multiply the KOfam score thresholds by this value (exec_annotation --threshold-scale; default: 1.0)
-v                        Debug messages (default level is INFO)
-q                        Errors only
```

`--circular` is for complete replicons. The search region of a recombinase gene near one end of the sequence then continues at the other end, and a shufflon that spans the first base is reported as one locus (`wraps_origin`). The sequence is also read without crossing the first base, so the option does not remove a call made without it. In 1,367 complete plasmids with Rci-type sites, 12% of the loci lie within 2.5 kb of a sequence end. Inverted-repeat detection (step 4) is not circular.


## Output structure

```
results/
└── <sample_id>/
    ├── 01_prokka/                             # Prokka outputs (when run)
    │   ├── <sample_id>.faa / .gff / .fna ...
    │   └── <sample_id>.contig_names.tsv       # Prokka contig ID -> input contig ID
    ├── 02_hmmsearch/
    │   ├── results/                           # Per-profile .tblout files
    │   └── hmm_hits.tsv                       # Hits above the bitscore threshold
    ├── 03_flanking/
    │   ├── <sample_id>_flanking.fasta
    │   └── flanking_regions.tsv
    ├── 04_inverted_repeats/
    │   ├── IRs_remapped.tsv                   # All IR pairs, contig coordinates
    │   └── IRs_filtered.tsv                   # After arm-length and identity filters
    ├── 05_shufflon_filter/
    │   ├── recognition_sites.tsv              # Every site of every cluster of recurring cores
    │   ├── site_clusters.tsv                  # One row per cluster: evidence, call, reason when not called
    │   └── IR_clusters.tsv                    # IR pairs grouped by proximity
    ├── 06_gff/
    │   ├── hmm_hits/  ir/  merged/            # Feature GFFs and the merged annotation
    └── 07_shufflon_windows/
        ├── shufflon_like_summary.tsv
        ├── inverton_like_summary.tsv
        ├── shufflon_like/{gffs,plots}/
        ├── inverton_like/{gffs,plots}/
        ├── <sample_id>_ir_cds_ko.tsv          # with --ko-profiles-dir
        ├── <sample_id>_ir_cds.faa
        └── <sample_id>_ir_cds_kofamscan.txt
```

Summary files are written only when at least one window of that category exists.

### Batches and failures

All samples of one invocation go through each step together, and the window files are written at the end. If an external tool fails on a sample (for example Prokka on a FASTA with no contig of 200 bp or more), that sample is dropped, the others are completed, the failures are listed in `<outdir>/failed_samples.tsv`, and the exit status is 2. A sample without any predicted protein is not a failure: it is reported with a warning and has no windows. For large collections run batches of a few hundred samples per invocation and give each batch its own `--outdir`: `failed_samples.tsv` is rewritten by every run, and concurrent runs into one directory have not been tested.

### Coordinates

All `.tsv` tables in `04_inverted_repeats/` and `05_shufflon_filter/` use 0-based starts and exclusive ends (`sequence[start:stop]` is the feature). GFF files and the summary tables in `07_shufflon_windows/` use 1-based inclusive coordinates. Window GFFs are in window-local coordinates; the header line `#shufflonfinder ... window_start=` and the summary table give the contig position.

### Key output files

`07_shufflon_windows/shufflon_like_summary.tsv` and `inverton_like_summary.tsv` — one row per CDS in a window. Window-level columns: `sample_id`, `window_id`, `contig`, `contig_original`, `window_start`, `window_end`, `window_length_bp`, `wraps_origin`, `n_ir_pairs`, `ir_coords`, `n_recognition_sites`, `recognition_site_coords` (`start-end(strand)`), `core_motif`, `site_architecture`, `shufflon_class` (`paired` or `convergent`), `site_family` (`Rci` or `novel`), `n_distinct_sites`, `chance_expectation`, `n_core_copies_elsewhere`, `recombinase_distance`, `distance_to_contig_end`, `n_invertible_segments`, `invertible_segment_coords`. CDS-level columns: `locus_tag`, `cds_start`, `cds_end`, `strand`, `product`, `cds_source`, `is_hmm_hit`, `hmm_profiles` (semicolon-separated), `gff_path`. For a locus that spans the first base of a circular sequence, `window_start` is greater than `window_end` and the window GFF and plot show it as one continuous stretch.

`site_architecture` lists the sites left to right by strand, with the gap between consecutive sites given as `J` (junction, ≤20 bp), `S` (segment, 100 bp to `--max-segment-length`) or `x` (neither). TP114 reads `+ S - J + S - J + S - J + S -`.

`05_shufflon_filter/site_clusters.tsv` — one row per cluster of recurring cores, called or not: `sample_id`, `IR_Chr` (contig), `cluster_id`, `start`, `end`, `wraps_origin`, `n_sites`, `n_distinct_sites`, `core_motif`, `core_length`, `site_strands`, `site_architecture`, `shufflon_class`, `site_family`, `complete` (both outer sites point into the locus), `chance_expectation`, `n_core_copies_elsewhere` (copies of the core on the rest of the contig), `longest_shared_repeat` (longest stretch identical between two sites), `recombinase_distance` (bp between the site array and the nearest recombinase gene beside it; negative when they overlap), `distance_to_contig_end` (bp between the locus and the nearer contig end; 0 when it spans the first base), `call`, `reason` (the first condition that an uncalled cluster fails). Most rows are uncalled: any 10-mer with three copies in a flanking region is listed. Use the table to see why an expected locus was not called.

`05_shufflon_filter/recognition_sites.tsv` — one row per site of every cluster: `sample_id`, `IR_Chr`, `cluster_id`, `site_index`, `SiteStart`, `SiteStop`, `Strand`, `SiteSequence`, `core_motif`, `shufflon_class`, `call`.

`05_shufflon_filter/IR_clusters.tsv` — IR pairs grouped by proximity, with `cluster_id`.

Window GFFs: `inverted_repeat` features are named `inverted_repeat_NN_FOR` / `_REV`; FOR and REV are the left and right arm of one pairwise alignment, not the orientation of a site. `recognition_site` features carry the site orientation in the strand column and `core_motif`, `cluster_id`, `site_index`, `shufflon_class` and `call` as attributes. `invertible_segment` features run from the start of one site to the end of the next.


## KOfamscan

With `--ko-profiles-dir`, the proteins of CDS that overlap an inverted repeat or a recognition site in a shufflon-like or inverton-like window are annotated with KOfamscan (`exec_annotation -f detail`). Per sample, `07_shufflon_windows/` then holds `<sample_id>_ir_cds.faa` (the proteins), `<sample_id>_ir_cds_kofamscan.txt` (the KOfamscan output) and `<sample_id>_ir_cds_ko.tsv` (one row per CDS and window category, with the best-scoring KO whose score reaches the threshold in `ko_accession`).

An `exec_annotation` call searches all KO profiles (about 28,000), however few proteins it is given, so it takes about half a CPU-hour even for one protein. The proteins of all samples of a run are therefore searched in one call and the output is split by sample. KOfamscan runs `hmmsearch -T 0` for every profile and assigns a KO by comparing the bit score of a hit with the KO's score threshold. Bit scores do not depend on the other proteins in the query, so the assignments are the same as with one call per sample. The E-values in `<sample_id>_ir_cds_kofamscan.txt` do depend on the number of proteins searched together; they are not used for the assignment. If the combined call fails, KOfamscan is run per sample. Its intermediate files go to a temporary directory under `--outdir`, which is removed afterwards.

`--ko-threshold-scale` multiplies every KO score threshold (`exec_annotation --threshold-scale`). A hit is marked `*` and its KO assigned when its score is at least the scaled threshold; the `thrshld` column of the KOfamscan output still shows the unscaled threshold. Values below 1 assign more KOs at lower stringency.


## HMM profiles

The 33 bundled profiles come from Pfam, NCBIfam/TIGRFAM, PANTHER, Gene3D, SUPERFAMILY and PIRSF and model tyrosine recombinases (phage-integrase fold, XerC/XerD, tyrosine-type DNA invertases, Flp) and serine recombinases (resolvase/invertase domain and its accessory domains, CcrB/CcrC), plus PF01548 (an IS110-family transposase domain) and PTHR36172 (which matched an IS200/IS605-family transposase in *E. coli* K-12).

A protein is a hit if it scores at or above `--bitscore` against any profile. One threshold is applied to all profiles rather than each model's gathering cut-off, so the profile names attached to a hit are family-level matches, not identifications: Rci of R64 and TP114 is reported under `PF00589`, `SSF56349`, `G3DSA_1.10.443.10`, `PTHR30349`, `NF040815` and `TIGR02224`, and Prokka labels it "Tyrosine recombinase XerC".


## Inverted repeat filtering

`einverted` is run with `-maxrepeat 750 -gap 100` at threshold 51 (match 5, mismatch −9) and threshold 75 (match 5, mismatch −15), on both orientations of each flanking region. Hits from the four runs are pooled; two hits are the same detection when all four arm coordinates agree within 3 bp. Pairs whose arms are less than 30 bp apart are discarded.

`--min-ir-arm-length` (default 13), `--max-ir-arm-length` (default 35) and `--min-ir-identity` (default 85%) select the pairs that are reported. `IRs_remapped.tsv` holds every pair before filtering and `IRs_filtered.tsv` the reported pairs.

Inverted-repeat pairs do not enter the shufflon call. They are weak evidence on their own: with the default filters, pairs occur about 4.0 times per 10 kb in *E. coli* K-12 DNA and about 2.9 times per 10 kb in the same DNA after dinucleotide shuffling (150 random 10-kb segments). Pairs inside a called shufflon are shown in its window; the others can form inverton-like windows.


## Shufflon call

Sites recognised by one recombinase share a conserved core, and recombination between two sites in opposite orientation inverts the DNA between them. Conditions 1–8 below use only these two facts and the position of the recombinase gene. They are necessary but, in real plasmid DNA, not sufficient: replication iterons, partition sites and the ends of mobile elements sometimes meet all of them. Condition 9 therefore asks that the motif be one that is known from characterised shufflons.

**Arrangement.** Sites are sorted by position and each gap between consecutive sites is classed as a junction `J` (≤20 bp: two sites back to back), a segment `S` (100 bp to `--max-segment-length`) or neither. Read in one direction, the sites must form *units*: one or more `+` sites followed by one or more `-` sites, all separated by segments. Units may follow each other only through a `- J +` junction.

```
paired       + S - J + S - J + S -            several units; R64, TP114 and other IncI-type shufflons
             + S - J + S + S - J + S -        a unit can hold more than two sites (R64)
convergent   + S + S + S - S - S -            a single unit, no junction
```

This is the set of arrangements that inversions can produce from each other. Inverting the DNA between a `+` site and a `-` site of a unit reverses the order and the orientation of the sites in between, which leaves a unit a unit; the junctions between units are not changed by inversions inside a unit, and an inversion that spans a junction carries it along as `- J +`. The conditions therefore hold for every inversion state of a locus, on either strand of the input. Copies of an insertion sequence, the ends of a transposon, direct repeats and tandem hairpins share a core in both orientations but are not arranged as units.

A cluster of sites that share an exact core of at least `--min-core-length` bp is called shufflon-like when all of the following hold:

1. **Units.** Every gap is a junction or a segment and the sites form units as described above.
2. **Ends.** The outermost sites point into the locus. A locus may instead end in a junction on one side (a shufflon cut by a contig end, or an extra half-junction); the outer site of that junction is reported but not counted. Junctions at both ends with no unpaired site are an array of hairpins and are not called.
3. **Class.** `paired`: at least one junction and at least two segments. `convergent`: no junction, sites in both orientations. Sites with a palindromic core have no orientation and are accepted only in the paired layout.
4. **Number of sites.** At least `--min-sites` counted sites are distinct. Sites that are identical over more than 105 bp are copies of one duplicated sequence and count once.
5. **Not a chance repeat.** The chance expectation is at most `--max-chance`. It is the expected number of motifs of the core's length with as many copies in a 5-kb window of random DNA with the base composition of the contig: *E* = *W* (2*W* *p*)^(*n*−1) / *n*!, with *W* = 5000, *n* the number of distinct sites and *p* the probability of the core. With the default 10⁻⁴, three sites need a core of about 13 bp and four sites about 11 bp.
6. **Not a dispersed repeat.** The copies of the core on the rest of the contig, beyond the number expected by chance, are at most twice the number of sites in the locus. REP elements, DNA-uptake sequences and insertion-sequence ends fail this.
7. **Not RNA genes.** Fewer than half of the sites lie in annotated tRNA, rRNA or tmRNA genes (copies of an RNA gene share long exact motifs).
8. **Recombinase beside the sites.** A recombinase gene (HMM hit) lies within `--max-recombinase-distance` bp (default 1000) of the outermost site, outside the site array; it may overlap the array by up to 100 bp. A recombinase gene between the sites does not count: that is the layout of a transposon with a resolvase gene between its terminal repeats.
9. **Known site family.** The core contains `CAATCC` or `AATCCGG` on either strand, that is, most of the octamer `CAATCCGG`. This octamer is shared by the `sfx` sites of every Rci-type shufflon used for validation: seven IncI-type plasmids and the 14 loci outside IncI plasmids listed by Katalinić et al. (ACS Synth. Biol., doi:10.1021/acssynbio.4c00790). `site_family` is then `Rci`. With `--novel-cores`, a locus with any other core (`site_family` = `novel`) is called when it has at least four distinct sites; see [Interpreting the two categories](#interpreting-the-two-categories).

When different motifs of one site family give clusters with different numbers of sites, the cluster with the most sites is tried first, and a cluster with fewer sites is accepted only if it leaves out at most one of them. Of called loci that overlap, one of a known site family takes precedence, then the one with the most distinct sites.

The core is reported in the orientation in which it reads 5'→3' on the forward strand at a `+` site. For Rci sites of IncI plasmids this is `GTGCCAATCCGGT`, the first 13 bp of the 19-bp repeat, and the strand agrees with the GenBank annotations of R64 and TP114. The reported site interval is the invariant core. The functional site is longer (the R64 `sfx` site is 31 bp, of which 19 bp are conserved); only the invariant part can be delimited from one sequence.

`site_clusters.tsv` gives the evidence for every cluster and, for uncalled ones, the first condition that failed. The conditions are tested in the order given, so a cluster whose `reason` is "the core is not of a known recognition-site family" meets conditions 1–8.


## Interpreting the two categories

**Shufflon-like** windows are positive calls with the sensitivity and specificity described under [Validation](#validation). `shufflon_class`, `site_family`, `core_motif`, `n_distinct_sites`, `chance_expectation` and `recombinase_distance` in the summary give the evidence for each call. A locus with a small `distance_to_contig_end` may be incomplete.

Calls with `site_family` = `novel` appear only with `--novel-cores`. They have the arrangement of a shufflon but a motif that is not known from one, and a minority of them (3 of 19 in the validation sample) were multiple-inversion systems when inspected (see [Validation](#validation)). Look at the genes in the window: alternative 3' ends of one gene (pilus tip adhesin, phage tail fibre) inside the segments support a shufflon; a replication initiator, partition or transposase gene between the sites does not.

**Inverton-like** windows are not positive calls. The criterion (one IR pair within 2 kb of a recombinase gene) is met near most recombinase genes by chance: *E. coli* K-12 MG1655 gives 28 inverton-like windows from 19 HMM-hit proteins. The two characterised invertible elements of that genome are outside the search space (the *fim* switch has 9-bp repeats; the e14 P-region is 1.8 kb, beyond `-maxrepeat 750`). Treat inverton-like windows as candidates to be tested with read-level evidence (for example PhaseFinder or PhaVa).


## Validation

Tested with `einverted` 6.6.0, HMMER 3.4 and Prokka 1.15.6. All numbers are for the default options unless stated.

### Reference shufflons

Ground truth for R64 and TP114 is the curated feature table of the GenBank record (tables in `tests/data/`); for the other IncI-type plasmids, every occurrence of the Rci 12-mer `GTGCCAATCCGG`.

| Sequence | Sites | Result |
|---|---|---|
| R64, AP005147.1 | 7 | 7/7 sites, correct strand and position; 4 segments (B, C, D, A); `paired` |
| TP114, MF521836.2 | 8 | 8/8 sites; 4 segments; `paired` |
| Reverse complement and 20-kb rotation of each | 7, 8 | identical calls |
| R64 and TP114 rotated so that the sequence starts inside the shufflon, `--circular` | 7, 8 | all sites, one locus, `wraps_origin` |
| R721 AP002527.1, ColIb-P9 AB021078.1, R621a AP011954.1, pCT FN868832.1, pHNSHP45 KP347127.1 | 6, 6, 7, 6, 4 | all sites |
| 30 in-silico inversion states (5 each of R64, TP114, CP027479.1, MN961672.1, CP015879.1, CP085531.1) | 7–17 | every site in every state, no extra site |

No recognition site outside the truth set was reported for any of these.

To repeat the acceptance test:

```bash
shufflonfinder --input-fasta MF521836.2.fasta --outdir out/
python tests/validate_reference.py out/MF521836.2 tests/data/TP114_MF521836.2_sites.tsv
```

### Published Rci-type shufflons outside IncI plasmids

Katalinić et al. (ACS Synth. Biol., doi:10.1021/acssynbio.4c00790) list 14 shufflon invertases with their `sfx` sites, in 14 chromosome and plasmid sequences of *Pectobacterium*, *Pseudomonas*, *Kosakonia*, *Enterobacter*, *Hafnia*, *Yersinia*, *Methylovorus* and *Burkholderia*. The listed sites form 15 loci (two in *B. ubonensis* CP020738.1), all of the `convergent` arrangement, with 3 to 17 sites. Fourteen of the 15 loci are called with every listed site (two with one further site). The locus of *M. glucosetrophus* plasmid pMsip01 is not called (see [Limitations](#limitations)). The previous version called none of them.

### Census of Rci-type sites in 142,805 plasmid sequences

Independently of the pipeline, all sequences of a plasmid database were scanned for the 10-mer `GCCAATCCGG`. 1,367 plasmids have 1,419 clusters of three or more copies within 2.5 kb of each other. By arrangement of the copies: 1,015 paired, 199 convergent, 166 paired but with an incomplete end (86 of them within 2.5 kb of a sequence end), 19 direct repeats, 20 other. The plasmids were split in two halves by a hash of their identifier. One half was used while the rules were developed; the other was run once after the rules were fixed.

Loci called with every site / loci:

| Half | Arrangement | Previous version | This version | This version, `--circular` |
|---|---|---|---|---|
| development | paired | 440/519 | 501/519 | 506/519 |
| development | convergent | 0/103 | 96/103 | 97/103 |
| development | paired, incomplete end | 11/63 | 14/63 | 24/63 |
| held-out | paired | 417/496 (84%) | 476/496 (96%) | 483/496 (97%) |
| held-out | convergent | 0/96 | 86/96 (90%) | 87/96 (91%) |
| held-out | paired, incomplete end | 21/103 | 18/103 | 34/103 |

Of the 22 held-out paired and convergent loci that are not called in full with `--circular`: 13 have no recombinase gene within the 5-kb search distance (6 are in plasmids without any recombinase hit; in the other 7 the nearest hit is more than 20 kb from the sites), 3 have the nearest recombinase gene 1.2–2.6 kb from the sites, 2 have too few distinct sites for a 10-bp core, and 4 are called with fewer sites than the motif count. In the 605 called held-out loci the recombinase gene is 12–972 bp from the outermost site (median 51, 99% within 468 bp, 4 loci beyond 500 bp), and 21 loci span the first base of the sequence.

### Random plasmids

Each sample was scanned independently for clusters of three or more copies of `G[CT]CAATCCGG` (both published variants of the Rci core) within 2.5 kb.

| Sample | Motif clusters, paired or convergent | Of these called in full (`--circular`) | Previous version | All shufflon-like calls |
|---|---|---|---|---|
| 800 plasmids (development) | not scanned | – | – | 6 (previous version: 4) |
| 4,000 plasmids (first held-out sample) | 37 | 36 | 25 | 37 |
| 4,000 plasmids (second held-out sample) | 36 | 35 | not run | 36 |

The 37 calls in the first held-out sample are the 36 above and one paired locus with an incomplete end. The 36 calls in the second are the 35 above and one locus that the linear motif scan could not see, because it spans the first base of the sequence. Every call in the three samples has a core of the Rci family.

The first held-out sample was first run before condition 9 existed, with a recombinase distance of 500 bp. Conditions 1–8 alone gave 68 calls: the 37 Rci-type loci and 31 loci with 14 other cores. On inspection two of the 14 were invertase systems of phage tail-fibre genes; the others were replication iterons (one RepFIB iteron arrangement accounted for 17 calls), partition sites, ends of insertion sequences and transposons, and repeats inside genes. This is why condition 9 was added. It was then tested on the second sample and on the control chromosomes below. The default of `--max-recombinase-distance` was 500 bp during these runs and was raised to 1000 bp afterwards; all numbers in this section are from a complete rerun with 1000 bp unless stated. The change added 4 calls in the held-out half of the census and 2 in the second random sample, and none in the development data or the chromosomes.

### Control chromosomes

No shufflon-like window in 25 complete chromosomes: *E. coli* K-12 MG1655, *S.* Typhimurium LT2, *P. putida* KT2440, *B. fragilis* NCTC 9343, *N. meningitidis* MC58 (development); *B. subtilis* 168, *P. aeruginosa* PAO1, *S. aureus* NCTC 8325, *V. cholerae* N16961 chromosome I, *K. pneumoniae* MGH 78578, *M. tuberculosis* H37Rv, *C. difficile* 630, *H. pylori* 26695, *L. monocytogenes* EGD-e, *S.* Typhi CT18 (first held-out set); *C. crescentus* CB15, *S. pneumoniae* TIGR4, *H. influenzae* Rd KW20, *C. jejuni* NCTC 11168, *Y. pestis* CO92, *A. baumannii* ATCC 17978, *L. pneumophila* Philadelphia 1, *E. faecalis* V583, *S. oneidensis* MR-1, *B. thetaiotaomicron* VPI-5482 (second held-out set). As far as we know, no Rci-type shufflon has been described in these chromosomes. *B. fragilis* has multiple-inversion loci of a kind that is out of scope (see [Limitations](#limitations)).

### Chance

The site search was repeated on dinucleotide-shuffled copies of 1,642 plasmids of the second held-out sample (two shuffles each, 4,743 search regions). No locus was called, with or without `--novel-cores`. One cluster in the shuffled sequences (97 Mb) was arranged as units with a chance expectation below 10⁻⁴, against 111 in the unshuffled sequences (48 Mb).

### `--novel-cores`

In the second held-out sample `--novel-cores` gave 19 calls in addition to the 36 Rci-type ones. Three were invertase systems of phage tail-fibre genes next to a serine invertase gene (cores `GCAGCATTTTCTTCTGAAA` and `TTGGTTTGGGGGAAGGCTC`). The other sixteen included ends of insertion sequences and transposons, replication iterons and repeats inside genes. In the 20 held-out chromosomes it gave two calls, both in *C. difficile* 630 (10- and 11-bp cores with 18 and 11 further copies elsewhere in the chromosome, next to large serine recombinase genes); neither looks like a shufflon. Treat `novel` calls as candidates to inspect.


## Limitations

- **A call is structural.** It says that a recombinase gene has beside it a set of sites arranged as invertible segments. Whether the segments invert has to be shown with read-level evidence.
- **Known site family.** By default only loci with Rci-type sites are called. Multiple-inversion systems with other sites (for example the invertase systems of phage tail-fibre genes) are reported only with `--novel-cores`, where they are mixed with other kinds of repeat.
- **Recombinase gene beside the sites.** Only DNA within `--flank-bp` of an HMM-hit protein is searched, and the gene must lie within `--max-recombinase-distance` of the site array. Multiple-inversion systems whose recombinase is encoded elsewhere in the genome, such as those of *Bacteroides fragilis* (Cerdeño-Tárraga et al. 2005, Science 307:1463; Nakayama-Imaohji et al. 2009, J Bacteriol 191:6003), are not found. A shufflon whose recombinase gene is missing, disrupted or on another contig is not called.
- **Exact core.** All sites must share an exact motif of at least 10 bp. Sites that share less, such as the degenerate crossover sites of serine invertases (Gin, Hin, Cin, Pin and the Min system of plasmid p15B), are not found. A site that differs from the others inside the core is not listed, and the locus is called only if the remaining sites meet the conditions.
- **Three sites need a long core.** With three distinct sites the core must be about 13 bp, with four about 11 bp. The published Rci-type locus of *Methylovorus glucosetrophus* plasmid pMsip01 (CP001675.1) is not called: it spans the first base of the sequence, its six sites share only 10 bp, and three of them are copies inside long inverted duplications (350–440 bp), which leaves three distinct sites.
- **Long repeats.** Loci that invert through repeats longer than 105 bp (for example *hsdS* specificity-gene shufflons) are treated as duplicated sequence and not called.
- **Extra or missing site.** The core is the longest motif shared by all sites, and for cores of 10–11 bp a chance copy inside the locus is occasionally reported as a site. Compare `SiteSequence` beyond the core when the exact number of sites matters.
- **Annotation.** The RNA-gene filter and the recombinase test use the annotation. The bundled profiles include two transposase families (PF01548, PTHR36172); a call whose only neighbouring hit is one of these deserves a second look (`hmm_profiles` in the summary).
- **Contig ends.** A shufflon cut by a contig end is called only if the remaining sites still meet the conditions; `distance_to_contig_end` shows how close a call is to an end. Shufflon repeats often break short-read assemblies.
- **Circular sequences.** Sequences are read as linear unless `--circular` is given. Inverted-repeat detection is always linear.
- **Segment length.** Consecutive sites more than `--max-segment-length` apart are not joined into one locus.


## Project layout

```
shufflonfinder/
├── shufflonfinder/              # Python package
│   ├── cli.py                   # CLI entry point
│   ├── utils.py                 # Logging, shell commands, path helpers
│   ├── sample_sheet.py          # Input parsing (FASTA, sample sheet)
│   ├── step_prokka.py           # Prokka wrapper, contig-name mapping
│   ├── step_hmmsearch.py        # Multi-profile HMM search
│   ├── step_flanking.py         # Flanking DNA extraction
│   ├── step_phava.py            # einverted IR detection, filtering and grouping of IR pairs
│   ├── step_sites.py            # Recognition sites from recurring cores, shufflon call
│   ├── step_gff.py              # GFF generation, merging, window classification
│   ├── step_clinker.py          # Gene-organisation plots
│   ├── step_kofamscan.py        # KOfamscan on IR-overlapping CDS
│   └── hmms/                    # Bundled HMM profiles (.hmm.gz)
├── tests/
│   ├── test_units.py            # Unit tests (pytest)
│   ├── test_sites.py            # Unit tests of site discovery and the shufflon call
│   ├── test_kofamscan.py        # Unit tests of the KOfamscan step
│   ├── validate_reference.py    # Acceptance test against curated sites
│   └── data/                    # Curated R64 and TP114 recognition sites
├── pyproject.toml
├── environment.yml
└── README.md
```


## License

MIT
