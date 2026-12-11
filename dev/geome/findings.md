# GEOME integration: findings and open questions

Working notes for building snpArcher sample sheets from GEOME projects.
Started 2026-12-11.

## How the data were gathered

All queries ran on 2026-12-11 against `https://api.geome-db.org`, without logging in. Results therefore show only the records visible to an anonymous caller.

- FASTQ records joined to their parents, in one call per project:
  `GET /records/fastqMetadata/json?q=_projects_:<id> _select_:[Event,Sample,Tissue]&limit=10000`.
  The response holds `fastqMetadata`, `Tissue`, `Sample` and `Event` lists. Every record carries its own `bcid` and `expeditionCode`.
- Project configuration (entities, unique keys, validation rules):
  `GET /projects/<id>/config`.
- SRA run accessions: `fastqMetadata[].bioSample.experiment.runAccessions`. When no SRA submission exists, `bioSample` is the string `"null"`.

GEOME's entity hierarchy is Event → Sample (`materialSampleID`) → Tissue (`tissueID`) → fastqMetadata (`identifier`). Extraction, photo and diagnostics entities also exist but are not needed here.

## Overview of the three example projects

| | 446 | 1 | 293 |
|---|---|---|---|
| FASTQ records | 1536 | 800 | 159 |
| with an SRA run | 1497 | 578 | 72 |
| paired-end | 1536 | 161 | 0 |
| library selection | all RANDOM (genome skims) | 727 Reduced Representation, 73 RANDOM | all Reduced Representation |
| expeditions | 8 | 13 | 2 |
| taxa | 1256 | 15 | 2 |

Every record with SRA data lists exactly one run accession.

## Findings

### 1. A BCID identifies a GEOME record, not an individual

A BCID is built as `ark:/21547/` + a prefix specific to one expedition and one entity type + the record's local ID. For example, `ark:/21547/Dzw2USNM:FISH:411102` is Sample `USNM:FISH:411102` in expedition `NMFS_FISHES_NovaSeq_01_02`. This holds for every record in all three projects.

A BCID is therefore globally unique and points to exactly one record. Nothing ensures that one organism has only one record. Whether a local ID may repeat is a per-project setting:

- Project 446: `materialSampleID` and `tissueID` are `uniqueAcrossProject: true`.
- Projects 1 and 293: `uniqueAcrossProject: false` for every entity, so IDs need only be unique within an expedition.
- Records in different projects are never linked.

### 2. Some specimens appear under more than one Sample BCID

**Project 446: 4 specimens, two Sample records each, in different expeditions.** Within each pair the museum catalog number, species, collection event and coordinates (to rounding) agree. For the Smithsonian specimen, the museum's own specimen ARK (`ark:/65665/...`, in `catalogNumber`) also agrees. The remaining differences are taxonomic or formatting updates, such as Sebastidae vs Scorpaenidae and *Limanda* vs *Myzopsetta proboscidea*. These are almost certainly the same physical specimen.

| Specimen | Sample BCID (expedition) | Sample BCID (expedition) |
|---|---|---|
| USNM:FISH:411102 | `ark:/21547/Dzw2USNM:FISH:411102` (NovaSeq_01_02) | `ark:/21547/EEX2USNM:FISH:411102` (MiSeqPilot_01) |
| UW:114063 | `ark:/21547/Dzw2UW:114063` (NovaSeq_01_02) | `ark:/21547/EGC2UW:114063` (NovaSeq_02_03) |
| UW:117294 | `ark:/21547/Dzw2UW:117294` (NovaSeq_01_02) | `ark:/21547/EGC2UW:117294` (NovaSeq_02_03) |
| UW:119875 | `ark:/21547/Dzw2UW:119875` (NovaSeq_01_02) | `ark:/21547/EGC2UW:119875` (NovaSeq_02_03) |

The Tissue is duplicated the same way: one `tissueID`, two Tissue records, two Tissue BCIDs.

The two copies appear to describe different sequencing runs of the same tissue, not one dataset entered twice. For `USNM:FISH:411102`, one copy is a MiSeq pilot run, on SRA as SRR14433900, and the other a NovaSeq 6000 run that is not on SRA. The UW copies list different filenames in two NovaSeq batches, and only one of each pair is on SRA. Both copies of a pair reuse the same FASTQ `identifier` (e.g. `USNM:Biorepository:AF4CF01.1`). That fits two separate batch uploads, not a second run added to an existing tissue.

**Project 1: 52 samples, three Sample records each.** These are all *Acanthurus olivaceus*, in expeditions `Acaoli_CyB_MG`, `Acanthurus_olivaceus_MGaither` and `Acanthurus_olivaceus_Michelle_Gaither`. All three copies share tissue ID, filename (e.g. `Acaoli_174.fq`), instrument and coordinates. Their collection events differ: one copy says year "Unknown", the others 2008. Only the `Acaoli_CyB_MG` copy has an SRA run. The IDs are lab-only labels with no museum voucher, so identity rests on matching labels and metadata. It is likely the same data uploaded three times, but that is not certain.

**Correct examples exist.** In 446, two specimens each have one Sample BCID with two sequenced tissues, all in one expedition, each tissue with its own SRA run:

- `ark:/21547/FDY2USNM:FISH:415621`: tissues `USNM:Biorepository:AC2WQ66` and `AC4YF58`.
- `ark:/21547/FDY2USNM:Fish:444631`: tissues `USNM:Biorepository:AL2IU02` and `AL2IU03`.

Each of those tissues also has its own NCBI BioSample, so NCBI sees two BioSamples for one fish. No example in any of the three projects shows one tissue with two FASTQ records under one Sample BCID, the simple re-sequencing case.

**Data entry error or data model problem?** Probably both. The model can represent re-sequencing correctly, because a Tissue can have several FASTQ records. In 446 the duplicates break the project's own uniqueness rule, which points to entry errors that got through, or that came before the rule. But every FASTQ record found its Tissue and Sample in its own expedition. If GEOME requires that, a lab that loads each sequencing batch as a new expedition cannot attach a new run to an existing sample except by entering the sample again. Projects 1 and 293 allow this outright.

**Effect on snpArcher now:** on the SRA route this resolves itself. In all 56 cases exactly one copy has an SRA run, so only one Sample BCID per specimen supplies reads. It will come back with the local-file route, where both runs could be available. The resolver should still report every repeated ID it sees.

### 3. Projects contain many species; snpArcher calls against one reference

Project 446 has 1256 taxa, and 1112 of them have a single sample. The unit that becomes a VCF is a project plus a taxon filter, and possibly an expedition filter. GEOME does not record a reference genome, so the user supplies one per taxon.

### 4. snpArcher v2 handles only paired-end reads

Both the SRA download (`download_sra` writes `_1`/`_2`) and the `fastq` input type expect pairs. That excludes 639 of 800 records in project 1 and all of project 293 until single-end support exists.

### 5. Smaller data issues the resolver must handle

- **`filenames` order is not reliable:** 8 paired records in 446 list R2 before R1. Naming also varies (`-1.fq.gz`, `.1.fastq.gz`), so R1 and R2 must be worked out from the names.
- **`scientificName` is often empty:**
  - empty for all 800 Sample records in project 1 and all 159 in 293;
  - 4 in 446 have no name at all.
  - Fall back to `genus` + `specificEpithet`. That still leaves 13 in project 1 and 4 in 446 with neither.
- **RAD libraries** (`librarySelection: Reduced Representation`) need `mark_duplicates: false`.
- **Missing coordinates:** 146 of the 1536 FASTQ records in 446 have no latitude/longitude on their Event. The QC map needs these.
- **Characters in IDs:** `materialSampleID` and `tissueID` in 446 contain colons, e.g. `USNM:FISH:411102`. Replacing every character outside `[A-Za-z0-9._-]` with `_` causes no collisions between distinct IDs in any of the three projects. The longest ID is 40 characters, within snpArcher's 80-character limit.

### 6. BCIDs cannot be snpArcher sample IDs

snpArcher's `sample_id` must match `^[A-Za-z0-9._-]+$` and is used in file paths. BCIDs contain `/` and `:`. The VCF sample name is currently `sample_id` throughout:

- the read-group `SM` tag (`rules/mapping.smk`);
- DeepVariant's `--sample_name`;
- the GenomicsDB sample-name map (`write_joint_gvcf_mapfile`);
- the QC and postprocess modules, which select samples from the VCF by `sample_id` (`bcftools view -S`) and join metadata on it.

See the decision below.

**Choosing a replacement for `:`.** snpArcher allows only letters, digits, `.`, `_` and `-` in `sample_id`. Across the 2,493 Sample IDs in the three projects:

- `_` appears in 798 IDs;
- `.` in 3;
- `-` in none;
- `:` in 1,523;
- no other non-alphanumeric character appears.

So replacing `:` with `-` can be undone exactly for every ID seen so far: add `ark:/21547/` back and turn each `-` into `:`. For example, `Dzw2USNM-FISH-411102` ↔ `ark:/21547/Dzw2USNM:FISH:411102`. Replacing with `_` cannot be undone, because `CI_2095835a` would come back as `CI:2095835a`. GEOME does allow hyphens and other characters in IDs, so the reverse mapping is not guaranteed for other projects.

Keeping `:` in file names is not an option either. rsync, scp and tar treat `name:rest` as a remote host, and Windows does not allow colons in file names.

**Recording the full BCID in the VCF header.** A `##SAMPLE` line per sample, tested with bcftools 1.25 and GATK 4.6.2:

```
##SAMPLE=<ID=Dzw2USNM-FISH-411102,BCID="ark:/21547/Dzw2USNM:FISH:411102",GEOME_project="446">
```

- **`bcftools view`:** keeps the lines.
- **`bcftools view -s`:** when subsetting samples, also keeps the lines for samples that were dropped. They are stale but harmless.
- **`bcftools merge`:** combines the lines from all inputs. If two inputs describe the same sample ID differently, it silently keeps the first.
- **`GATK SelectVariants`:** keeps the lines but strips the quotes. That is still valid, because the values contain no commas.
- **`GATK ValidateVariants`:** accepts the file.
- **PLINK and similar formats:** drop the header entirely. The manifest and `sample_metadata.csv` must carry the BCID as well.

### 7. What GEOME records about FASTQ files

**Fields.** GEOME's config defines `filenames` as "List of filenames to be uploaded to NCBI Genbank SRA". It holds bare file names only. There is no directory, size, checksum or read-direction field. GEOME's photo records, by contrast, do store file locations (`originalUrl`, `img128`, `img512`, `img1024`).

**Naming conventions differ by project:**

| Project | Extensions | R1/R2 naming | Names tied to the record ID |
|---|---|---|---|
| 446 | `.fastq.gz`, `.fq.gz` | `X.1.1.fastq.gz`/`X.1.2.fastq.gz`, or `X-1.fq.gz`/`X-2.fq.gz` | all 3072 |
| 1 | `.fq`, `.fastq` (uncompressed) | `_R1`/`_R2`, `.1`/`.2`, `.R1`/`.R2` | 833 of 961 |
| 293 | `.fq.gz` | single-end | none: names are demultiplexing barcodes, e.g. `10_I6_GTAT.fq.gz` |

**Names are not unique to a run.**
- In 446, both records of `USNM:FISH:411102` list `USNM:Biorepository:AF4CF01-1.fq.gz` and `-2.fq.gz`: the MiSeq pilot run (SRR14433900) and the NovaSeq run that is not on SRA.
- In project 1, the 52 triplicated *Acanthurus* records share their file names.

So a file name alone cannot locate a file or say which run it belongs to.

**Listing the files of one sample:**
- **One search call** returns the sample's FASTQ records with their filenames, including all tissues: `GET /records/fastqMetadata/json?q=_projects_:446 and materialSampleID = "USNM:FISH:415621"`.
  - The search also works as `Sample.materialSampleID = "…"`.
  - It returns every expedition's copy of the specimen. To pin one Sample BCID, add `and _expeditions_:[CODE]`.
  - Searching by BCID is not supported: it fails with "Unknown Column".
- **The record resolver** goes one level down per call: `GET /records/<BCID>?includeChildren=true&includeParent=true`. A Sample lists its Tissues, and a Tissue lists its FASTQ records.

**Checking against SRA.** I could not confirm that the names match what was submitted to SRA. NCBI's SRA data locator returned "no healthy upstream" (HTTP 503) on 2026-12-11. ENA does not hold the submitted file names for runs submitted to NCBI.

## Candidate demo cohorts

Each entry is paired-end, has all runs on SRA, and has a reference genome at NCBI. Sizes are from ENA.

| Project | Taxon | Samples | Total Gbp | Reference |
|---|---|---|---|---|
| 446 | *Foetorepus agassizii* | 8 | 12.7 (1.1–1.9 each) | GCA_040954885.2, scaffold N50 20 Mb, 679 Mb |
| 446 | *Pristipomoides filamentosus* | 18 | 35.9 (1.5–2.5 each) | GCA_988285465.1, contig-level, N50 12 kb |
| 446 | *Lutjanus kasmira* | 8 | 17.5 | GCA_051995275.1, scaffold N50 73 kb |
| 1 | *Coryphaenoides rupestris* | 60 WGS (+89 RAD) | 643 total for all 149 | GCA_002895965.2, scaffold N50 62 kb |

Proposed first demo: *Foetorepus agassizii*. Genome-skim depth is about 2× per sample.

## Sample sheet generator

`workflow/lib/geome.py`, run as `pixi run geome-sheet`. The tests are in `tests/test_geome.py`, using a cut-down real response in `tests/data/geome/`.

```
pixi run geome-sheet --project 446 --list-taxa
pixi run geome-sheet --project 446 --taxon "Foetorepus agassizii" --outdir DIR
pixi run geome-sheet --from-snapshot DIR/geome_records.json.gz --outdir DIR2
```

It writes four files:

- **`samples.csv`:** one `srr` row per run.
  - `sample_id`: the file-safe Sample BCID.
  - `library_id`: the file-safe fastqMetadata BCID.
  - `mark_duplicates`: `false` for Reduced Representation libraries, otherwise blank, so the config default applies.
- **`sample_metadata.csv`:** lat/long from the Event, plus `geome_bcid`, `geome_project`, `geome_expedition`, `geome_material_sample_id` and `taxon`.
- **`geome_manifest.json`:**
  - the query, when it ran and whether it was logged in;
  - counts;
  - every sample with its full chain of BCIDs and BioSample;
  - repeated specimens;
  - excluded records with reasons;
  - warnings.
- **`geome_records.json.gz`:** the raw API response. `--from-snapshot` rebuilds the same sheet from it.

Besides collisions, it stops in three other cases:
- an ID longer than 80 characters, which snpArcher would reject;
- one SRA run listed by more than one FASTQ record;
- existing output files, unless `--force` is given.

Results on 2026-12-11, not logged in:

| Run | Samples | Runs | Excluded records | Notes |
|---|---|---|---|---|
| 446, *Foetorepus agassizii* | 8 | 8 | 0 | |
| 446, all taxa | 1495 | 1497 | 39 (no SRA run) | Two specimens have two tissues each, so two rows each. The 4 repeated specimens are included once, from the copy with reads. 144 samples have no coordinates. |
| 1, all taxa | 149 | 149 | 651: 639 single-end, 222 no SRA run, some both | All 149 are *Coryphaenoides rupestris*. |
| 1, *Coryphaenoides rupestris* | 149 | 149 | 0 | 89 RAD samples get `mark_duplicates=false`; 60 WGS samples are left blank. |
| 293 | 0 | 0 | 159 (all single-end) | Writes nothing and exits with an error. |

**Checks against the workflow:**
- *Foetorepus* sheet: a snpArcher dry run with the default workflow profile, reference GCA_040954885.2, and QC and postprocess on plans 122 jobs, with no errors.
- All of 446 and *Coryphaenoides*: the sample sheets and metadata load and validate when planning the `setup` target.

## Open questions for GEOME (John)

1. Can a FASTQ record or Tissue in one expedition link to a Sample in another expedition of the same project? If not, how should a lab record a re-sequenced tissue?
2. Why do the 4 repeated `materialSampleID`s in 446 exist despite `uniqueAcrossProject: true`? Was the rule added after they were loaded?
3. Are the three *Acanthurus olivaceus* expeditions in project 1 the same data uploaded three times? Is one of them the official copy?
4. Is there a supported way to record that two records are the same organism? `fromSample` is empty in all three projects; `fromTissue` is set on 13 tissues in 446.
5. How should a script log in to read a private project: token type, lifetime, scope?
6. Any rate limits or paging guidance? `limit=10000` returned each project in one call.
7. For the local-file extension (Facundo's issue): paths differ between clusters. Could GEOME store a named storage location plus a relative path, so each site maps the location to its own directory? File names alone are ambiguous (finding 7). Could each file also carry:
   - a checksum (MD5), so snpArcher can confirm it has the right file;
   - its read direction (R1/R2), rather than leaving it to be guessed from the name?
8. Could GEOME provide a file-safe identifier for each Sample, using only letters, digits, `.`, `_` and `-`, the way an NCBI BioSample accession works? Alternatively, could it restrict local IDs to those characters? Then one string could be the file name, the VCF sample name and the resolvable identifier, with no conversion. Today's BCIDs contain `/` and `:`, and the `:` comes from local IDs such as museum catalog numbers.

## Decisions

- **Made:** development and testing proceed without resolving the duplicate-specimen issue (finding 2). The resolver reports repeated IDs and, for now, uses the record that supplies reads.
- **Made: VCF sample names** (finding 6). snpArcher uses one identifier everywhere: `sample_id`, file names and the VCF sample column. As with BioSample accessions today, there is no separate label column and no renaming step. That identifier is a file-safe form of the Sample BCID: `ark:/21547/` is dropped and unsafe characters are replaced. Each sample's full BCID is recorded in a `##SAMPLE` header line, in the manifest and in `sample_metadata.csv`.
- **Made, for the demo:** every character outside `[A-Za-z0-9._-]` in the BCID's local part is replaced with `-`. On all data seen so far this can be undone exactly; see finding 6. Revisit before production; see open question 8.
- **Made:** when an ID cannot be converted back exactly, the GEOME script warns rather than fails. That happens when the original local ID already contains `-`, or an unsafe character other than `:`. The full BCID is still in `sample_metadata.csv`, the manifest and the VCF header.
- **Made:** if two different BCIDs produce the same file-safe ID, the script stops. snpArcher merges rows that share a `sample_id`, so the two records would silently become one VCF column. This needs two IDs in the same expedition that differ only in replaced characters, such as `A:B` and `A-B`. No such case appears in the three projects.
