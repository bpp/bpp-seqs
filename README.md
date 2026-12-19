# bpp-seqs

Inspect biological sequence-data files and convert them to the per-locus
alignment format required by **BPP** (Bayesian Phylogenetics and
Phylogeography). It detects file types from content, cross-validates the inputs,
and either converts them or tells you exactly what is still missing.

## Install

**Homebrew (macOS):**

```
brew install bpp/tap/bpp-seqs
```

**Prebuilt binaries:** the [latest release](https://github.com/bpp/bpp-seqs/releases)
has `linux-x86_64` (fully static: runs on any distribution, including HPC
clusters), `macos-arm64` and `macos-x86_64` (need only system libraries).
htslib is linked in, so there is nothing else to install:

```
tar xzf bpp-seqs-*-<platform>.tar.gz
./bpp-seqs-*/bpp-seqs --version
```

The macOS binaries are built without lzma, so they cannot read CRAM files that
use the (uncommon) lzma codec; Homebrew builds have no such limit.

## Build from source

Requires [htslib](https://github.com/samtools/htslib). On macOS:
`brew install htslib`. On Linux: `conda install -c bioconda htslib` or build
from source.

```
make           # release build (dynamic htslib)
make debug     # -g + ASan/UBSan
make test      # run the integration suite
make install   # install to /usr/local/bin (override with PREFIX=...)
```

For a self-contained binary, link htslib statically (this is what the release
CI does):

```
( cd htslib && ./configure --disable-libcurl --disable-plugins && make )
make HTSLIB_A="$PWD/htslib/libhts.a" HTSLIB_INC="$PWD/htslib"
```

## How it works: inspect, then convert

Every run **inspects** first — classifies each input, samples records, and
cross-validates the set (do the BAM `@SQ` contigs match the reference and the
BED? are the Imap samples present in the data?). From that it picks a
**workflow** and decides whether it can proceed:

Two of those checks are treated as fatal, because no useful output exists once
they fail: reads aligned to a **different reference** than the one supplied, and
a set of **BAMs aligned to different references** as each other. Both are caught
by comparing contig *lengths*, not just names — two builds of one assembly share
contig names but differ in length (GRCh37 chr22 is 51,304,566 bp, GRCh38 chr22
is 50,818,468), so names alone cannot tell them apart. A mismatch reports
`REFERENCE_MISMATCH`, refuses to convert, and exits non-zero; `--dry-run` still
inspects. Only contigs present in both are compared, so a BAM sliced out of a
whole-genome alignment may keep all its `@SQ` lines while the reference to hand
is a single chromosome.

CRAM reads are decoded against the reference FASTA you supply, not the path
recorded in the CRAM header (which usually exists only on the machine that
wrote it). A CRAM given without a reference is reported as `READS_UNREADABLE`.

A `--phased-vcf` is reconciled against the BAMs too. It arrives by flag rather
than positionally, so it is checked separately from the inputs above — adding it
to the input set would change which workflow is selected. A VCF that does not
name the BED's chromosomes, or shares no sample with the BAMs, can phase nothing
and would silently emit reference bases at every variable site, so it reports
`PHASED_VCF_MISMATCH` and blocks. Covering only *some* of the samples is
legitimate — that is how a phased reference panel is combined with unphased
genomes — so it warns with `PHASED_VCF_PARTIAL` and proceeds, phasing what it
can and falling back to IUPAC for the rest.

- If `--out PREFIX` is given **and** every required input is present, it
  **converts** and writes the BPP files.
- Otherwise (or with `--dry-run`, or without `--out`) it stops at inspection and
  reports `missing[]` — the specific pieces still needed.

```
bpp-seqs [options] file1 file2 ...
```

Files may be given in any order; type is detected from content, not extension.

Subcommands sit alongside this flow: `bpp-seqs windows` builds a BED of
candidate loci when you don't have one, `bpp-seqs extract` subsets an
already-converted BPP file, `bpp-seqs mask` blanks positions outside each
sample's mappability mask, and `bpp-seqs check` verifies a sequence file's
locus, sequence and site counts. See [Subcommands](#subcommands).

## Input formats and the workflow each selects

| Inputs you provide | Workflow | Still needs |
|--------------------|----------|-------------|
| BAM/CRAM + reference FASTA + BED + Imap | `bam2bpp` | — (ready) |
| BAM/CRAM, no BED | `bam2bpp_needs_bed` | a BED (loci) |
| BAM/CRAM + BED, no reference | `bam2bpp_needs_ref` | a reference FASTA (+`.fai`) |
| gVCF + BED + Imap | `gvcf2bpp` | — (ready) |
| gVCF, no BED | `gvcf2bpp_needs_bed` | a BED (loci) and an Imap |
| Aligned FASTA (one MSA per locus) + Imap | `fasta2bpp` | — (ready) |
| PHYLIP + Imap | `phylip2bpp` | — (ready) |
| NEXUS + Imap | `nexus2bpp` | — (ready) |
| FASTQ | `needs_alignment_first` | align to a reference first (BAM+ref+BED) |
| Plain (non-gVCF) VCF | `vcf_not_recommended` | use the BAMs or a gVCF instead |
| Assembled contigs (FASTA) | `assembly_not_supported` | define loci and align first |

A convertible workflow that is missing a piece names it in `missing[]` with a
description of the exact format expected, rather than failing silently.

### Loci (BED)

Read-based inputs (BAM/CRAM, gVCF) need a **BED** defining the locus intervals:
`chrom <TAB> start <TAB> end [<TAB> name]`, 0-based start, exclusive end. Each
interval becomes one BPP locus, and its chrom names must match the data's
contigs. Alignment inputs (FASTA MSA / PHYLIP / NEXUS) are already per-locus, so
they need no BED.

### Imap

The **Imap** (sample → population mapping) is required for every conversion. It
may be passed with `--imap FILE` or positionally. `bpp-seqs` cross-checks it
against the samples actually present and flags orphans in either direction.

### Phasing (`--phasing`)

How diploid genotype calls become sequences (the `--phasing` flag — this is
*not* the BPP control-file `phase=` line, which is reported separately as
`recommended_phase`):

- `iupac` (default) — heterozygous sites as IUPAC ambiguity codes; one sequence
  per individual.
- `split` — two unphased haplotypes per diploid individual.
- `haploid` — a single major-allele sequence per individual.
- `vcf` — apply true phase from a phased VCF (`--phased-vcf FILE`).

Under `vcf`, the VCF is authoritative: every covered position starts as the
reference base and only VCF records overwrite it. A site the reads call
non-reference but the VCF never mentions therefore keeps the reference base.
bpp-seqs counts those and reports them:

```
Note: 61 of 180 site-by-sample genotypes called non-reference from the reads
      have no record in 'phased.vcf.gz'; the reference base was kept (33.9%).
```

**Read this as a disagreement, not as lost data.** The read-based call mixes
genuine variants the panel omits (rare and private ones, or classes it did not
include) with sequencing and mapping error that the panel deliberately filters
out. Discarding the latter is the panel working correctly. bpp-seqs cannot
separate the two, so it reports the count and leaves the judgement to you.

The count comes from whichever caller `--caller` selected, which matters: on the
100 kb example the same data yields 62 disagreements under `--caller counts` but
30 under the default `consensus`. The extra 32 are sites the count-threshold
caller reads as variants for want of an error model — they are a strict subset
of the consensus caller's calls, and 28 of them sit within 100 bp of another,
which is mismapping rather than variation.

A non-zero count is normal with any filtered panel. A high fraction is worth
checking against `--phasing split`, which calls from the reads alone.

## Options

Unknown or abbreviated long options are rejected (exact match only), so a
mistyped flag is an error, not a silent no-op. `bpp-seqs --help` prints the same
list.

### General

| Option | Meaning |
|--------|---------|
| `--out PREFIX` | Output file prefix; required for conversion |
| `--dry-run` | Inspect only; never convert |
| `--json` | Emit JSON on stdout instead of human-readable text |
| `--json-indent N` | JSON indentation width [2] |
| `--quiet` | Suppress stderr progress messages |
| `-h`, `--help` | Show help and exit |
| `--version` | Show version and exit |

### Input

| Option | Meaning |
|--------|---------|
| `--imap FILE` | Imap file (sample → population mapping) |
| `--reference FILE` | Force FILE to be treated as the reference FASTA, skipping the content-based reference-vs-contigs classifier |

### Sample selection

Applies to every workflow. By default every individual in the data is kept.

| Option | Meaning |
|--------|---------|
| `--samples NAME[,…]` | Keep only these individuals (union with `--samples-file`) |
| `--samples-file FILE` | Keep the individuals named in the first column of FILE, one per line (`#` comments allowed) — so a copy of the Imap trimmed to the wanted rows works |
| `--exclude-samples NAME[,…]` | Keep every individual except these |

Names are individual ids: the part of a sequence name after `^` (or the whole
name, in FASTA/PHYLIP/NEXUS), a BAM/CRAM's sample, or a VCF sample column. Under
`--phasing split` both haplotypes of a sample go together. A name that matches
no individual is an error, so a typo cannot silently leave someone in (or out).
`--exclude-samples` cannot be combined with the other two.

Locus QC (`--max-missing`, `--min-snps`) sees only the kept individuals, and
`PREFIX.imap` lists only them. A population left with no individuals is named
on stderr: the control file's species count must drop to match.

```sh
# 90 individuals in the FASTA loci; convert only the 20 listed in keep.imap
bpp-seqs --out run4 locus_*.fa --imap all.imap --samples-file keep.imap
```

### Base calling

Applies to BAM/CRAM input only.

| Option | Meaning |
|--------|---------|
| `--caller MODE` | `consensus` (default) or `counts` |

`consensus` is the samtools/Gap5 Bayesian model, vendored from samtools 1.23.1
and verified byte-identical to `samtools consensus -A` by the test suite. It
weighs every observation by its base quality, caps that by mapping quality,
adjusts for local quality minima and mismatch density, and masks positions it
cannot call confidently.

`counts` is the original caller: rank raw allele counts and call a heterozygote
when the minor allele clears `--het-freq`. It has no error model, so at modest
depth a single miscalled base can carry a site. It is kept so results from
earlier versions remain reproducible, and is used automatically by
`--phasing split`, `haploid` and `vcf`, which need two resolved haplotypes that
a consensus caller does not produce.

On the 100 kb, 4-sample example the two differ at 0.10% of bases. The
consensus caller reports 64 variable sites against the counts caller's 84; of
the 21 positions where `counts` calls a heterozygote and `consensus` does not,
only 2 appear as variants in the curated 1000 Genomes panel for those same
individuals, and 17 of 20 lie within 100 bp of another such position — the
signature of mismapping rather than real variation.

### Phasing

Applies to BAM/CRAM and gVCF input; alignment inputs (FASTA MSA / PHYLIP /
NEXUS) are already resolved sequences and ignore it.

| Option | Meaning |
|--------|---------|
| `--phasing MODE` | `iupac` (default), `split`, `haploid`, or `vcf` — see [Phasing](#phasing---phasing) above |
| `--phased-vcf FILE` | Phased VCF supplying true phase for `--phasing vcf` |

### Base/read filtering

Applied while piling up reads, so these affect **BAM/CRAM input only**. They are
accepted but ignored for gVCF and alignment inputs.

| Option | Default | Meaning |
|--------|---------|---------|
| `--min-bq INT` | 20 | Minimum base quality for a read base to count |
| `--min-mq INT` | 20 | Minimum mapping quality for a read to count |
| `--min-dp INT` | 5 | Minimum depth to call a base (below this → `N`) |
| `--het-freq FLOAT` | 0.20 | Minor-allele frequency threshold for a heterozygote call |

### Locus filtering

Applied by every conversion workflow.

| Option | Default | Meaning |
|--------|---------|---------|
| `--min-length INT` | 100 | Minimum locus length in bp |
| `--max-missing FLOAT` | 0.5 | Maximum fraction of `N` per locus |
| `--min-snps INT` | 1 | Minimum segregating sites per locus |
| `--keep-invariant` | off | Keep loci with no variation |

### Exit status

`0` on success — including an inspection that reports missing items, since
`incomplete` is a usable answer, not an error. `1` on a conversion or system
error.

## Output

A conversion writes four files under `PREFIX`:

| File | Contents |
|------|----------|
| `PREFIX.txt` | the BPP sequence file (per-locus alignments) |
| `PREFIX.imap` | the Imap actually used |
| `PREFIX.stats.tsv` | per-locus statistics |
| `PREFIX.loci.tsv` | the locus table |

## JSON output (`--json`)

`--json` emits a single machine-readable object (the same shape for inspection
and conversion), so `bpp-seqs` can drive a pipeline. Top-level fields:

| Field | Meaning |
|-------|---------|
| `status` | `complete` (converted / ready) or `incomplete` (something missing) |
| `workflow` | the selected workflow (table above), or `unknown` |
| `ready_to_run` | true iff a convertible workflow has no missing items |
| `files_provided[]` | per input: `type`, `n_samples`, `sample_names`, `has_phase_info`, `phased_fraction`, `has_coverage_bands`, `warnings`, … |
| `cross_validation` | contig/reference/Imap consistency checks and any `issues[]` |
| `missing[]` | each gap as `{item, description}` — e.g. `imap_file`, `bed_file`, `reference_fasta` |
| `recommended_phase` | the suggested BPP control-file `phase=` line (`"0 0 0 0"`/`"1 1 1 1"`, one per species) |
| `output_files` | `null`, or `{sequences, imap, stats, loci}` after a conversion |
| `warnings[]` | non-fatal advisories |

## Examples

```sh
# Inspect a gVCF: what is still needed before it can be converted?
bpp-seqs --json --dry-run cohort.g.vcf.gz
#   -> workflow: gvcf2bpp_needs_bed, missing: [imap_file, bed_file]

# Convert BAMs to BPP input
bpp-seqs --out run1 aln/*.bam reference.fa loci.bed samples.imap

# Convert a gVCF with explicit loci and haploid phasing
bpp-seqs --out run2 --phasing haploid cohort.g.vcf.gz loci.bed samples.imap

# Aligned FASTA loci straight to BPP
bpp-seqs --out run3 locus_*.fa samples.imap
```

For worked examples on real published data — one per workflow, with citations
and licences — see [`examples/`](examples/). Examples 01–03 (FASTA, PHYLIP,
NEXUS) ship with the repository and run straight after a clone; 04–05 (BAM,
gVCF) fetch a 1000 Genomes slice with `./setup.sh`.

## Subcommands

Two verbs sit alongside the main inspect/convert flow. Each takes its own
options; run `bpp-seqs VERB --help` for the authoritative list.

### `bpp-seqs windows` — build a BED of candidate loci

Tiles a genome with fixed-size windows and writes them as a BED, for when you
have BAM/CRAM or gVCF input but no locus definitions yet. `INPUT` may be a
reference FASTA, a BAM/CRAM, or a VCF/gVCF — anything carrying chromosome names
and lengths.

```
bpp-seqs windows INPUT --window-size W [filters] --out OUT.bed
```

| Option | Meaning |
|--------|---------|
| `--window-size W` | Locus size in bp (required) |
| `--out FILE` | Output BED path; `-` writes to stdout (required) |
| `--step S` | Stride between window starts [window-size, i.e. non-overlapping] |
| `--include-chrom NAME[,…]` | Only consider these chromosomes |
| `--exclude-chrom NAME[,…]` | Skip these chromosomes |
| `--autosomes-only` | Skip sex chromosomes, mitochondria, and unplaced / random / alt / decoy contigs by name heuristic |
| `--skip-edges N` | Drop the first and last N bp of every chromosome |
| `--exclude-regions FILE` | Subtract the intervals in this BED before windowing |
| `--min-spacing G` | Require ≥ G bp between consecutive kept windows on a chromosome |
| `--n-loci N` | Randomly sample N windows from the survivors (omit to keep all) |
| `--seed S` | Seed for that sampling [0] |
| `--json` | Emit a JSON summary on stdout in addition to the BED |
| `-h`, `--help` | Show help and exit |

Filters apply in the order listed. Output is a 4-column BED (chrom, 0-based
start, exclusive end, `locusN`), ready to pass straight back in as loci.

```sh
# 500 windows of ~500 bp, ≥10 kb apart, autosomes only, edges skipped
bpp-seqs windows ref.fa --window-size 500 --min-spacing 10000 \
                 --n-loci 500 --autosomes-only --skip-edges 100000 \
                 --seed 42 --out loci.bed
```

### `bpp-seqs extract` — subset an existing BPP file

Reads a BPP sequence file and writes a new one holding a subset of its loci
and/or individuals. A sibling `<INPUT>.loci.tsv` (if present) supplies source
coordinates and is filtered to the same subset; `<INPUT>.imap` is copied
through, less any deselected individuals.

```
bpp-seqs extract INPUT.txt --out PREFIX [selection ...]
```

| Option | Meaning |
|--------|---------|
| `--out PREFIX` | Output file prefix (required) |
| `--loci NAME[,…]` | Keep these locus names (union with `--loci-file`) |
| `--loci-file FILE` | One locus name per line |
| `--range A-B[,C-D]` | Keep loci by 1-based index (1 = first locus) |
| `--first N` | Keep the first N loci |
| `--last N` | Keep the last N loci |
| `--chrom NAME` | Keep loci whose `source_chrom` is NAME (needs a `.loci.tsv`) |
| `--min-sites N` | Keep loci with `n_sites` ≥ N |
| `--max-sites N` | Keep loci with `n_sites` ≤ N |
| `--invert` | Keep the loci *not* matching the selection |
| `--samples NAME[,…]` | Keep only these individuals in every kept locus |
| `--samples-file FILE` | Keep the individuals in FILE's first column (a trimmed Imap works) |
| `--exclude-samples NAME[,…]` | Keep every individual except these |
| `--imap FILE` | Use this Imap instead of `<INPUT>.imap` |
| `--loci-tsv FILE` | Use this provenance instead of `<INPUT>.loci.tsv` |
| `--json` | Emit a JSON summary on stdout |
| `--quiet` | Suppress stderr progress |
| `-h`, `--help` | Show help and exit |

At least one selection is required, and the different kinds compose with AND.
A sample selection on its own keeps every locus; a locus left with no
sequences is dropped, and as at conversion a name matching no individual is an
error. Loci are not re-filtered for variation after individuals are removed —
convert with `--samples` instead if that matters.
`--range`, `--first`, and `--last` union with each other, and index positions in
the **input** file — not positions within some other filter's result. Writes
`PREFIX.txt`, plus `PREFIX.loci.tsv` and `PREFIX.imap` when those sidecars exist.

```sh
# Every chr1 locus with at least 500 sites
bpp-seqs extract run1.txt --chrom chr1 --min-sites 500 --out subset

# A quick 50-locus test set
bpp-seqs extract run1.txt --first 50 --out smoke

# The same loci without two individuals
bpp-seqs extract run1.txt --exclude-samples ind7,ind12 --out run1.no7_12
```

### `bpp-seqs mask` — mask unmappable positions per sample

Replaces positions outside a sample's mappability mask with `N` in an existing
BPP sequence file. Short reads cannot be placed uniquely across repeats and
segmental duplications: reads from a paralogous locus map to the wrong place
and bring the differences between the paralogs with them, which looks like a
clean heterozygote at good depth and base quality. No base caller can reject
that — the mapper made the error, not the sequencer — so it has to be masked
using precomputed mappability tracks.

```
bpp-seqs mask INPUT.txt --masks FILE --out PREFIX [options]
```

Masking is **per site, per sample**, not per locus. Each genome has its own
coverage and so its own callable set, while loci are shared across samples;
writing `N` lets one sample be missing where another has data. BPP reads `N` as
missing data provided the control file sets `cleandata = 0`.

`--masks` is a two-column file, `<sample> <TAB> <path to BED>`. Each BED lists
the positions that **pass** (the convention of the 1000 Genomes accessibility
masks and the archaic-genome filter BEDs); anything outside them becomes `N`.
Samples not named in `--masks` are copied through unchanged — that is how to
leave panel-phased samples alone, whose bases came from a VCF rather than from
read mapping.

The input's `<INPUT>.loci.tsv` is required: without each locus's source
coordinates there is no way to know which genome positions its columns
describe.

| Option | Meaning |
|--------|---------|
| `--masks FILE` | Sample → mask-BED table (required) |
| `--out PREFIX` | Output file prefix (required) |
| `--max-missing FLOAT` | After masking, drop loci whose missing fraction exceeds this. Off by default — but masking runs after the conversion's QC, so without it the surviving locus set no longer means what the conversion reported |
| `--loci-tsv FILE` | Use this provenance instead of `<INPUT>.loci.tsv` |
| `--imap FILE` | Use this Imap instead of `<INPUT>.imap` |
| `--json` | Emit a JSON summary on stdout |
| `--quiet` | Suppress stderr progress |
| `-h`, `--help` | Show help and exit |

Writes `PREFIX.txt`, plus `PREFIX.loci.tsv` (the kept loci) and `PREFIX.imap`
when the input has them.

```sh
bpp-seqs mask run1.txt --masks masks.tsv --max-missing 0.5 --out run1.masked
```

### `bpp-seqs check` — verify a sequence file

Identifies a sequence file's format from its content (gzip allowed) and checks
that it agrees with what it declares. Nothing is written.

```
bpp-seqs check FILE [--nloci N] [--json]
```

| Format | What is checked |
|--------|-----------------|
| BPP / PHYLIP | Every locus: its `<n_seqs> <n_sites>` header against the number of sequences that follow and the number of sites in each. Sequential, wrapped (indented continuation rows) and interleaved layouts are all followed. |
| FASTA | One locus; every record must have the same length. |
| NEXUS | One locus, or one per `CHARSET`; the `MATRIX` must match `DIMENSIONS ntax`/`nchar` and each `CHARSET` must lie within `nchar`. |

| Option | Meaning |
|--------|---------|
| `--nloci N` | Also require exactly N loci (e.g. the control file's `nloci`) |
| `--json` | Emit the report as JSON: `format`, `ok`, `n_loci`, `errors[]` (`code`, `locus`, `line`, `message`) and `loci[]` (declared and found counts per locus) |
| `-h`, `--help` | Show help and exit |

Error codes: `SEQ_COUNT` (sequences found ≠ declared), `SITE_COUNT` (a
sequence's length ≠ declared, or FASTA records of unequal length), `NLOCI`
(≠ `--nloci`), `CHARSET_RANGE`, `NEXUS_PARSE`, `NO_LOCI`. Lines are read whole
whatever their length. Exit status: `0` the file passes, `2` errors were found,
`1` a usage error or a file that is not a sequence alignment.

```sh
bpp-seqs check run1.txt --nloci 349
```
