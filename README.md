# ShufflonFinder

<p align="center">
  <img src="shufflon_pipeline.png" alt="shufflonfinder pipeline overview" width="100%"/>
</p>

Annotate shufflons in bacterial genomes and plasmids. A shufflon is a set of contiguous DNA segments that a site-specific recombinase (Rci in IncI plasmids) inverts independently or in groups; each segment is delimited by short recognition sites that share a conserved core. ShufflonFinder searches predicted proteins for site-specific recombinases, looks for inverted repeats in the DNA around each hit with EMBOSS `einverted`, derives the conserved core shared by those repeats, reports every occurrence of the core as a strand-aware recognition site, and calls a shufflon when the sites are laid out as contiguous invertible segments. Each locus is written as a GFF window with a gene-organisation plot.

The pipeline also lists inverted-repeat pairs that lie next to a recombinase gene without forming a shufflon ("inverton-like" windows). These are unverified candidates; see [Interpreting the two categories](#interpreting-the-two-categories).


## How it works

1. **Prokka** annotates raw genome FASTAs to produce protein sequences (.faa), gene coordinates (.gff) and contigs (.fna). Skipped when you supply pre-annotated inputs.

2. **HMM search** runs `hmmsearch` for each bundled profile against each sample's proteins. The profiles model tyrosine and serine site-specific recombinases (integrases, invertases, resolvases). Hits at or above `--bitscore` are kept; a protein matching several profiles gives one entry listing all of them.

3. **Flanking extraction** maps each hit protein to its coordinates through the GFF and extracts the gene plus `--flank-bp` (default 5 kb) on each side.

4. **Inverted repeat detection** runs `einverted` at two thresholds (51 and 75) on each flanking region *and on its reverse complement*, pools the hits with coordinate-based deduplication, and computes percent identity between arms. Both orientations are searched because `einverted` does not report the same repeats for a sequence and its reverse complement; without this the result would depend on which strand was deposited. Coordinates are translated back to the contig.

5. **Candidate clusters.** IR pairs are filtered by arm length and identity and clustered by proximity (`--cluster-distance`). A cluster with at least `--min-ir-pairs` pairs (default 2) and a density of at least `--min-ir-density` pairs/kb becomes a candidate.

6. **Recognition sites.** For each candidate cluster the conserved core is derived from the repeat arms: the longest k-mer (≥ `--min-core-length`, default 10 bp) present in both arms of the largest number of pairs, compared in a strand-independent way. The core is then trimmed to the longest sub-motif shared by the largest number of sites, and every exact occurrence in the cluster region is reported as a recognition site with its strand. The search continues outward from each newly found site until no more are found.

7. **GFF generation and merging** adds `hmm_hit`, `inverted_repeat` and `recognition_site` features to the annotation GFF.

8. **Window extraction and classification.** Each cluster is classified as:

   * **Shufflon-like** when its recognition sites follow the shufflon architecture (see [Shufflon call](#shufflon-call)).
   * **Inverton-like** when it is not shufflon-like but at least one complete IR pair lies within 2000 bp of an HMM-hit CDS.

   Other clusters are skipped. Each window GFF carries `inverted_repeat`, `recognition_site`, `hmm_hit`, `CDS` and `invertible_segment` features.

9. **Plots.** One PNG and one SVG per window: recognition sites (black) and inverted repeats (one colour per pair) above the gene line, CDS and recombinase on it, invertible segments below.

10. **KOfamscan on IR-overlapping CDS** (optional, `--ko-profiles-dir`) extracts the proteins of CDS that overlap an inverted repeat or recognition site in any window and runs KOfamscan on them.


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

# Pre-annotated samples (skip Prokka)
shufflonfinder --sample-sheet samples.tsv --outdir results/

# With KO annotation of IR-overlapping CDS
shufflonfinder --input-fasta genomes/ --outdir results/ --ko-profiles-dir ko_profiles/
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
--flank-bp INT            DNA extracted on each side of a hit protein, bp (default: 5000)
--window-size INT         Distance for grouping unclustered IRs and attaching HMM hits to a window (default: 3000)
--min-ir-arm-length INT   Minimum IR arm length, bp (default: 13)
--max-ir-arm-length INT   Maximum IR arm length reported, bp (default: 35)
--min-ir-identity FLOAT   Minimum percent identity between IR arms (default: 85.0)
--min-ir-pairs INT        Minimum IR pairs for a cluster to become a candidate (default: 2)
--min-sites INT           Minimum recognition sites for a shufflon-like call (default: 3)
--min-core-length INT     Minimum length of the conserved core motif, bp (default: 10)
--cluster-distance INT    Maximum gap between IR pairs chained into one cluster (default: 1000)
--min-ir-density FLOAT    Minimum IR pairs per kilobase in a cluster (default: 1.0)
--skip-prokka             Use <name>.faa / <name>.gff next to each input FASTA instead of running Prokka
--ko-profiles-dir PATH    KOfamscan profile directory (must contain profiles/ and ko_list)
-v                        Debug messages (default level is INFO)
-q                        Errors only
```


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
    │   ├── IRs_shufflon_candidates.tsv        # IR pairs in candidate clusters
    │   └── recognition_sites.tsv              # Core-motif sites of candidate clusters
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

All samples of one invocation go through each step together, and the window files are written at the end. If an external tool fails on a sample (for example Prokka on a FASTA with no contig of 200 bp or more), that sample is dropped, the others are completed, the failures are listed in `<outdir>/failed_samples.tsv`, and the exit status is 2. For large collections run batches of a few hundred samples per invocation and give each batch its own `--outdir`: `failed_samples.tsv` is rewritten by every run, and concurrent runs into one directory have not been tested.

### Coordinates

All `.tsv` tables in `04_inverted_repeats/` and `05_shufflon_filter/` use 0-based starts and exclusive ends (`sequence[start:stop]` is the feature). GFF files and the summary tables in `07_shufflon_windows/` use 1-based inclusive coordinates. Window GFFs are in window-local coordinates; the header line `#shufflonfinder ... window_start=` and the summary table give the contig position.

### Key output files

`07_shufflon_windows/shufflon_like_summary.tsv` and `inverton_like_summary.tsv` — one row per CDS in a window. Window-level columns: `sample_id`, `window_id`, `contig`, `contig_original`, `window_start`, `window_end`, `window_length_bp`, `n_ir_pairs`, `ir_coords`, `n_recognition_sites`, `recognition_site_coords` (`start-end(strand)`), `core_motif`, `site_architecture`, `n_invertible_segments`, `invertible_segment_coords`. CDS-level columns: `locus_tag`, `cds_start`, `cds_end`, `strand`, `product`, `cds_source`, `is_hmm_hit`, `hmm_profiles` (semicolon-separated), `gff_path`.

`site_architecture` lists the sites left to right by strand, with the gap between consecutive sites given as `J` (junction, ≤20 bp), `S` (segment, ≥100 bp) or `x` (neither). TP114 reads `+ S - J + S - J + S - J + S -`.

`05_shufflon_filter/recognition_sites.tsv` — one row per recognition site: `sample_id`, `IR_Chr` (contig), `cluster_id`, `SiteStart`, `SiteStop`, `Strand`, `SiteSequence`, `core_motif`, `n_supporting_pairs` (IR pairs whose two arms both contain the core), `in_einverted_arm` (False for sites that no reported `einverted` arm covers).

`05_shufflon_filter/IRs_shufflon_candidates.tsv` — IR pairs of candidate clusters with `cluster_id`.

Window GFFs: `inverted_repeat` features are named `inverted_repeat_NN_FOR` / `_REV`; FOR and REV are the left and right arm of one pairwise alignment, not the orientation of a site. `recognition_site` features carry the site orientation in the strand column. `invertible_segment` features run from the start of one site to the end of the next.


## HMM profiles

The 33 bundled profiles come from Pfam, NCBIfam/TIGRFAM, PANTHER, Gene3D, SUPERFAMILY and PIRSF and model tyrosine recombinases (phage-integrase fold, XerC/XerD, tyrosine-type DNA invertases, Flp) and serine recombinases (resolvase/invertase domain and its accessory domains, CcrB/CcrC), plus PF01548 (an IS110-family transposase domain) and PTHR36172 (which matched an IS200/IS605-family transposase in *E. coli* K-12).

A protein is a hit if it scores at or above `--bitscore` against any profile. One threshold is applied to all profiles rather than each model's gathering cut-off, so the profile names attached to a hit are family-level matches, not identifications: Rci of R64 and TP114 is reported under `PF00589`, `SSF56349`, `G3DSA_1.10.443.10`, `PTHR30349`, `NF040815` and `TIGR02224`, and Prokka labels it "Tyrosine recombinase XerC".


## Inverted repeat filtering

`einverted` is run with `-maxrepeat 750 -gap 100` at threshold 51 (match 5, mismatch −9) and threshold 75 (match 5, mismatch −15), on both orientations of each flanking region. Hits from the four runs are pooled; two hits are the same detection when all four arm coordinates agree within 3 bp. Pairs whose arms are less than 30 bp apart are discarded.

`--min-ir-arm-length` (default 13) and `--min-ir-identity` (default 85%) apply to every pair. `--max-ir-arm-length` (default 35) limits which pairs are *reported*; pairs with arms up to three times that length are still used to seed clusters and to derive the core, because an arm that spans two abutting recognition sites (2 × site + junction) carries the core motif. They are not written to `IRs_filtered.tsv` or to any GFF.

`IRs_remapped.tsv` holds every pair before filtering and `IRs_filtered.tsv` the reportable pairs.


## Shufflon call

Pair counts are weak evidence: with the default filters, inverted-repeat pairs occur about 4.0 times per 10 kb in *E. coli* K-12 DNA and about 2.9 times per 10 kb in the same DNA after dinucleotide shuffling (150 random 10-kb segments). The call therefore rests on the recognition sites.

Sites recognised by one recombinase share a conserved core, so a cluster in which no core of at least `--min-core-length` bp is shared by two or more IR pairs is never shufflon-like. When a core is found, the sites are sorted by position and each gap between consecutive sites is classed as a junction (≤20 bp) or a segment (≥100 bp). A cluster is shufflon-like when:

1. it has at least `--min-sites` sites (default 3);
2. every gap is a junction or a segment;
3. there is at least one junction, the two sites of each junction are in opposite orientation, and all junctions have the same orientation pattern;
4. there are at least two segments;
5. an outermost site that borders a segment points into the shufflon (if junctions read `- J +`, the leftmost site is `+` and the rightmost `-`);
6. the segments are contiguous: junctions outnumber the places where two segments are separated by a single site (R64 and R621a have one such place and two junctions; the other shufflons tested have none).

Conditions 1–5 hold in every inversion state of a shufflon; none of the conditions depends on the strand of the input, and they tolerate a shufflon cut by a contig end. Interspersed repeats (for example dRS3 repeats and DNA-uptake sequences in *Neisseria*) also share a core in both orientations but fail conditions 2, 3, 5 or 6.

The core is reported in the orientation in which it reads 5'→3' on the forward strand at the leftmost site. For Rci sites this is `GTGCCAATCCGGT`, the first 13 bp of the 19-bp repeat, and the strand agrees with the GenBank annotations of R64 and TP114.

The reported site interval is the invariant core. The functional site is longer (the R64 `sfx` site is 31 bp, of which 19 bp are conserved); only the invariant part can be delimited from one sequence.


## Interpreting the two categories

**Shufflon-like** windows are positive calls with the specificity described under [Validation](#validation).

**Inverton-like** windows are not. The criterion (one IR pair within 2 kb of a recombinase gene) is met near most recombinase genes by chance: *E. coli* K-12 MG1655 gives 28 inverton-like windows from 19 HMM-hit proteins. The two characterised invertible elements of that genome are outside the search space (the *fim* switch has 9-bp repeats; the e14 P-region is 1.8 kb, beyond `-maxrepeat 750`). Treat inverton-like windows as candidates to be tested with read-level evidence (for example PhaseFinder or PhaVa); they are useful for ranking, with `n_recognition_sites`, `core_motif` and the arm identity in the GFF as guides.


## Validation

Tested on `einverted` 6.6.0, HMMER 3.4, Prokka 1.15.6. Ground truth for R64 and TP114 is the curated feature table of the GenBank record (tables in `tests/data/`); for the other plasmids, every occurrence of the Rci spacer-plus-arm 12-mer `GTGCCAATCCGG`.

| Sequence | Sites | Result |
|---|---|---|
| R64, AP005147.1 | 7 | 7/7 sites, correct strand and position; 4 segments (B, C, D, A) |
| TP114, MF521836.2 | 8 | 8/8 sites; 4 segments |
| Reverse complement and 20-kb rotation of each | 7, 8 | identical calls |
| R721, AP002527.1 | 6 | 6/6 |
| ColIb-P9, AB021078.1 | 6 | 6/6 |
| R621a, AP011954.1 | 7 | 7/7 |
| pCT, FN868832.1 | 6 | 6/6 |
| pHNSHP45, KP347127.1 | 4 | 4/4 |
| *E. coli* K-12 MG1655, *S.* Typhimurium LT2, *P. putida* KT2440, *B. fragilis* NCTC 9343, *N. meningitidis* MC58 (chromosomes) | – | no shufflon-like window |

No recognition site outside the truth set was reported for any plasmid.

As a larger check without curated ground truth, 800 randomly chosen complete plasmids (Prokka annotations, sample-sheet mode) gave four shufflon-like windows, all in *E. coli* plasmids and all with the Rci core (`GTGCCAATCCGGT`, or `GCCAATCCGGT` where a site differs in the first two bases). Twenty-two other clusters with three or more core-sharing sites (iteron-like and other repeats) were not called.

The same 800 sequences were scanned independently for the 10-mer `GCCAATCCGG` on both strands. Six plasmids have three or more occurrences within 2.5 kb of each other:

- four have back-to-back site pairs; these are the four shufflon-like calls, with the same number of sites (7, 7, 6, 6);
- one (CP042168.1) has six identical copies on one strand about 2 kb apart, which are direct repeats;
- one (CP085531.1, *Vogesella* sp. XCS3) has eight sites that match the Rci consensus `GCCAATCCGGTNNNTGG`, three on one strand followed by five on the other, between a type II/IV secretion gene and a tyrosine recombinase gene. This is probably a shufflon of a different architecture and it is **not called**: every pair of opposite-strand sites is more than 750 bp apart, and there are no back-to-back sites (see [Limitations](#limitations)).

To repeat the acceptance test:

```bash
shufflonfinder --input-fasta MF521836.2.fasta --outdir out/
python tests/validate_reference.py out/MF521836.2 tests/data/TP114_MF521836.2_sites.tsv
```

The seven shufflons used here are all Rci-type shufflons of IncI1, IncI2, IncIγ and IncK plasmids, in which neighbouring segments are separated by two back-to-back sites. Sensitivity has been measured only for that architecture. The method does not use the Rci site sequence, but the conditions under [Shufflon call](#shufflon-call) assume the architecture, and the CP085531.1 locus above shows that a multiple-inversion locus arranged differently is missed.


## Limitations

- **Linear input.** Sequences are not treated as circular. A shufflon split by the start of a plasmid sequence is found only in part (if at all), and a recombinase gene within `--flank-bp` of a contig end has a shorter search region.
- **Architecture.** A shufflon-like call needs back-to-back site pairs (junctions) between segments, as in IncI-type shufflons. A locus whose sites are all separated by segments, for example the probable shufflon of *Vogesella* plasmid CP085531.1 (site orientations `+ + + - - - - -`), is not called and is not otherwise flagged. No shufflon-like call is therefore not evidence that a sequence has no multiple-inversion system.
- **Segment length.** `einverted -maxrepeat 750` limits the pairs that seed a cluster to arms less than 750 bp apart. Sites farther out are still found once a core is known, as long as consecutive sites are within 1 kb of each other.
- **Exact core.** A site must contain the core exactly. A degenerate site that differs within the core is not reported.
- **Two seed pairs.** A cluster needs two IR pairs that both contain the core. A shufflon in which `einverted` reports fewer is missed.
- **Fragmented assemblies.** Shufflon repeats often break short-read assemblies; a truncated shufflon is called only if the remaining sites still satisfy the conditions above.
- **Recombinase required.** Only DNA within `--flank-bp` of an HMM-hit protein is searched.
- **Repeat families.** A repeat family whose copies happen to be arranged like shufflon segments would be called; the `core_motif` column makes such cases easy to recognise.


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
│   ├── step_phava.py            # einverted IR detection, core motif, recognition sites
│   ├── step_gff.py              # GFF generation, merging, window classification
│   ├── step_clinker.py          # Gene-organisation plots
│   ├── step_kofamscan.py        # KOfamscan on IR-overlapping CDS
│   └── hmms/                    # Bundled HMM profiles (.hmm.gz)
├── tests/
│   ├── test_units.py            # Unit tests (pytest)
│   ├── validate_reference.py    # Acceptance test against curated sites
│   └── data/                    # Curated R64 and TP114 recognition sites
├── pyproject.toml
├── environment.yml
└── README.md
```


## License

MIT
