# Other databases for genomes and habitat metadata

Survey date: 2026-12-14. Everything below was read from the live site, docs or public API on that date unless marked **unverified**. No accounts, tokens or terms acceptance were used, so anything behind a login is reported as "needs login".

Reference point: the pipeline downloads GenBank assemblies at level `chromosome,complete` and reads habitat from BioSample free text (`host`, `isolation_source`, `env_*`, `geo_loc_name`, `collection_date`).

## Baseline: how many species does NCBI itself give us?

Counted from `https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/assembly_summary.txt` (rows with `version_status = latest`, grouped by `species_taxid`):

| Filter | Species with >= 1 | >= 50 | >= 200 | >= 500 |
|---|---|---|---|---|
| Chromosome + Complete (what the pipeline downloads) | 20,431 | 210 | 54 | 20 |
| Same, excluding metagenome-derived | | 193 | 53 | 20 |
| Complete Genome only, excluding metagenome-derived | | 179 | 49 | 19 |

So lowering the bar from "many hundreds" to 50 adds about 140 species (the 50-199 band). No other database below adds complete genomes beyond this; they add draft assemblies or metadata.

```bash
curl -s https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/assembly_summary.txt \
 | awk -F'\t' '!/^#/ && $11=="latest" && ($12=="Complete Genome"||$12=="Chromosome"){n[$7]++}
     END{for(k in n){if(n[k]>=50)a++; if(n[k]>=200)b++; if(n[k]>=500)c++} print a,b,c}'
```

Side note: current counts for the pilot species are 917 (*S. pyogenes*), 891 (*L. monocytogenes*) and 585 (*T. pallidum*), which do not match the `Genomes` column in `pilot_3species.csv` (1421 / 1754 / 759). Not investigated.

## Comparison

| Database | Holds | Habitat metadata | Links to NCBI accessions | Access | Species with >= 50 strains | Verdict |
|---|---|---|---|---|---|---|
| **BV-BRC** | Isolate genomes mirrored from GenBank/RefSeq, re-annotated; 1.38 M bacterial, 71,368 complete | `isolation_source` (free text), `host_name`, curated `host_group`, `host_common_name`, `isolation_country`, `collection_year`, `habitat`. On complete genomes: source 74%, host 61%, host_group 56%, country 85%, year 83% | Yes: `biosample_accession` 99.9%, `assembly_accession` (GCA_) 69% of complete genomes | Open REST API, no key for public data | Complete: **158** (>=200: 38, >=500: 12). Any status: 1,970 / 660 / 282 | **Metadata join** by BioSample, plus a one-call species pick-list. Integrate first |
| **NCBI Pathogen Detection** | Isolates (assemblies and read sets) for 128 pathogen groups | Same BioSample text plus `epi_type` (clinical / environmental), `IFSAC_category`, `source_type`, `host_disease`, `ontological_term`; sparse outside food pathogens | Yes: `asm_acc` (GCA_ with version), `biosample_acc` | Open FTP TSV per group, BigQuery | Not counted (128 groups; large files) | **Metadata join** by `asm_acc` for the species it covers |
| **PubMLST (BIGSdb)** | Curated isolate records with typing; 143 organism databases, many with assemblies | Per-database controlled fields (e.g. `tissue_source`, `primary_disease`, `epidemiology`, `country`, `year`) | Fields `biosample_accession`, `NCBI_assembly_accession` exist; fill rate not measured | Open REST API; unauthenticated calls only see records submitted up to 2024-12-31 | Databases with >= 50 genome records: **69** (>=200: 50, >=500: 40). Per database, not per species | **Metadata join** for species it curates; best structured clinical-source fields |
| **BacDive** | Strain phenotype records for culture-collection strains (97,334 strains) | Free-text sample type and host, country, plus 3-level isolation-source tags (`#Host > #Human > ...`); 57% of strains have an isolation source | Yes: genome accessions as `GCA_` without version; lookup by accession works | Open API v2 (no registration since Feb 2026), SPARQL, CC BY 4.0 | By strain count: 173 species labels (139 excluding "sp."); 33 / 14 at 200 / 500. With a linked genome: **1** (*E. coli*) | Too few genome-linked strains per species to test ecotypes. Use its tag vocabulary only |
| **EnteroBase** | Assemblies built from public short reads plus user uploads, with cgMLST; 1.93 M strains in 10 genera | Curated `Source Niche` / `Source Type` / `Source Details`, country, year | Unverified (docs say records carry accession codes of the source data; API example shows no GCA field) | API needs a per-database token requested by email; academic use only | Needs login. Public genus totals only (see below) | Good niche labels for 10 genera, but draft assemblies and gated access. Second wave |
| **AllTheBacteria** | 2.76 M uniformly assembled draft genomes from all INSDC isolate reads (to May 2025) | ENA sample metadata snapshot (same INSDC free text) | Keyed by INSDC sample; exact scheme not stated on the pages read | Open: OSF, AWS, `atb` CLI, SQLite | Not counted (needs the species-calls file from OSF) | **Genome source** only if the pipeline accepts draft assemblies. Not now |
| **GTDB** (r232) | Taxonomy over NCBI genomes (isolates, MAGs, SAGs) | Copies of NCBI fields only (`ncbi_isolation_source`, `ncbi_country`) | Yes: `ncbi_genbank_assembly_accession`, `ncbi_biosample` | Open bulk files | **1,447** bacterial species clusters (>=200: 348, >=500: 123), all assembly levels, MAGs included | Pick-list with corrected species boundaries. Optional |
| **proGenomes** (v4) | 1.9 M quality-filtered NCBI genomes in >30,000 species clusters | 8 coarse habitat classes (aquatic, soil, host, food, disease ...); in v3 derived by keyword from PATRIC, 21% of genomes | Partly verified: search accepts NCBI assembly IDs | Open bulk files | Not counted | Second-hand BV-BRC metadata. Skip |
| **JGI GOLD** | Project catalogue (533,542 organisms), no sequences | Controlled 5-level ecosystem path | Unverified | Excel dumps; API needs ORCID login and MFA | Not counted | Best vocabulary, but login-gated and JGI-centric. Skip for now |
| **Earth Microbiome Project** | 16S amplicon tables (about 25,000 samples in release 1), plus EMP500 shotgun and metabolomics. **No isolate genomes** | EMPO (3 levels, mapped to ENVO) per sample | No | Qiita, FTP, redbiom | Not applicable | Cannot supply strains or per-strain habitat. Not useful |

## Details

### BV-BRC (formerly PATRIC)

- **Holds.** Bacterial and viral genomes imported from GenBank/RefSeq and re-annotated. 1,384,724 public bacterial genomes; 71,368 with `genome_status = Complete`.
- **Habitat.** Fields seen on live records: `isolation_source`, `host_name`, `host_common_name`, `host_group`, `isolation_country`, `geographic_group`, `collection_year`, `habitat`, `disease`, `additional_metadata`. `host_group` is a small curated vocabulary (Human 22,298; Nonhuman mammal 5,289; Plant 4,085; Avian 1,521; Insect 1,496; Fish 917 among complete genomes), with some case duplicates. `isolation_source` is free text copied from BioSample ("soil" and "Soil" are separate values).
- **Completeness on complete bacterial genomes (n = 71,368).** biosample 71,323; assembly_accession 48,996; isolation_source 52,629; host_name 43,199; host_group 40,032; isolation_country 60,879; collection_year 58,986.
- **Coverage vs NCBI.** It lags GenBank for some species and labels levels differently: *S. pyogenes* 430 complete (GenBank 900), *L. monocytogenes* 740 (813), *C. jejuni* 663 (787), *T. pallidum* 185 (18 complete, 585 with chromosome level), *F. psychrophilum* 98 (65 complete, 123 with chromosome level). Treat it as metadata, not as the genome source.
- **Access.** `https://www.bv-brc.org/api/{collection}/`, RQL or Solr syntax, facets, cursor paging. Docs state public data currently needs no token. A CLI and FTP site exist but their doc pages returned 403 to automated fetches (**unverified**). Licence not found.
- **50+ query (run).**

  ```bash
  curl -H 'Accept: application/solr+json' \
   'https://www.bv-brc.org/api/genome/?and(eq(genome_status,Complete),eq(superkingdom,Bacteria))&facet((field,species),(mincount,50),(limit,-1))&limit(1)'
  ```

  Result: 158 species >= 50, 38 >= 200, 12 >= 500. Dropping the `genome_status` clause gives 1,970 / 660 / 282, but that list includes labels such as "uncultured bacterium".
- **Per-species metadata query (run).**

  ```
  https://www.bv-brc.org/api/genome/?and(eq(species,Streptococcus%20pyogenes),eq(genome_status,Complete))&select(genome_id,assembly_accession,biosample_accession,host_name,host_common_name,host_group,isolation_source,isolation_country,collection_year,habitat)&limit(25000)
  ```

- **Verdict.** Join on `biosample_accession` (the pipeline already has it per genome) and fill `host` / `country` / `year` where BioSample is blank or `host_group` is cleaner. One HTTP call per species in `steps/niche_metadata.py`.
- Sources: https://www.bv-brc.org/api/doc/ , live API responses.

### NCBI Pathogen Detection

- **Holds.** Isolates for 128 organism groups (list at https://ftp.ncbi.nlm.nih.gov/pathogen/Results/), including many that are not classic food pathogens: *Streptococcus pyogenes*, *Treponema pallidum*, *Flavobacterium psychrophilum*, *Listeria*, *Campylobacter*, *Legionella pneumophila*, *Pseudomonas putida*, 26 *Enterobacter* species.
- **Habitat.** One TSV per group with `isolation_source`, `host`, `host_disease`, `epi_type`, `source_type`, `IFSAC_category`, `ontological_term`, `food_origin`, `geo_loc_name`, `collection_date`, `lat_lon`. Sample file checked (*F. psychrophilum*, 447 isolates): `asm_acc` 432, host 347, isolation_source 293, epi_type 172, source_type 94, IFSAC_category 0, ontological_term 0. The added value over raw BioSample is `epi_type` and, for food pathogens, IFSAC categories.
- **Links.** `asm_acc` (e.g. `GCA_000064305.2`) and `biosample_acc` in every file.
- **Access.** Anonymous FTP: `https://ftp.ncbi.nlm.nih.gov/pathogen/Results/<Group>/latest_snps/Metadata/PDG*.metadata.tsv`. Also on Google BigQuery. Public domain US government data (**licence wording unverified**).
- **50+.** Not counted: needs a row count of 128 metadata files, some very large. Row count of each file gives it directly.
- **Verdict.** Join by `asm_acc`. Download one TSV for the species' group and add `epi_type` as a third niche variable.
- Sources: https://www.ncbi.nlm.nih.gov/pathogens/ , https://www.ncbi.nlm.nih.gov/pathogens/pathogens_help/ , FTP listing.

### PubMLST / BIGSdb (and BIGSdb-Pasteur)

- **Holds.** Curator-reviewed isolate records with MLST/cgMLST and, for many, assembled contigs. 143 organism isolate databases (excluding rMLST, plasmid, phage and test).
- **Habitat.** Fields differ per database and are mostly controlled lists. *S. pyogenes*: `country` (controlled), `continent`, `year`, `primary_disease`, `tissue_source`, `epidemiology_1` (community / hospital), `age_category`. List them with `GET /db/<db>/fields`.
- **Links.** `bioproject_accession`, `biosample_accession`, `NCBI_assembly_accession`, `run_accession` fields exist in the *S. pyogenes* database. Fill rate not measured; the sample record checked had none.
- **Access.** `https://rest.pubmlst.org`. Without authentication the API answers but states: "restricted to accessing data that was submitted on or prior to 2024-12-31". Full data needs a free account (OAuth or API key). Licence/terms not found in the API docs (**unverified**).
- **50+ query (run).** `GET https://rest.pubmlst.org/db` then, per database, `/isolates?page_size=1` and `/genomes?page_size=1` and read `records`. Isolates: 130 databases >= 50, 97 >= 200, 74 >= 500. With genome assemblies: 69 / 50 / 40. Largest: *Campylobacter jejuni/coli* 87,682 genomes, *Neisseria* 76,073, *S. pneumoniae* 43,909, *S. aureus* 30,986. Pilot species: *S. pyogenes* 614, *T. pallidum* 602, *F. psychrophilum* 74. Counts are per database (often a genus), not per species, and are capped at 2024-12-31.
- **BIGSdb-Pasteur.** Same software and API at `https://bigsdb.pasteur.fr/api/db`; 16 isolate databases including *Listeria*, *Klebsiella*, *Bordetella*, *Yersinia*, *Leptospira*. Counts not run.
- **Verdict.** Metadata join on `NCBI_assembly_accession` or `biosample_accession` via `POST /db/<db>/isolates/search`. Needs a small species-to-database map and a per-database field map, so more work than BV-BRC.
- Sources: https://rest.pubmlst.org/db , https://bigsdb.readthedocs.io/en/latest/rest.html

### BacDive

- **Holds.** Phenotype and provenance records for 97,334 culture-collection strains (20,060 type strains). Not a genome store. 17,607 strains have a linked genome sequence.
- **Habitat.** Section "Isolation, sampling and environmental information": free-text `sample type`, `host species`, `country`, `geographic location`, dates, plus `isolation source categories` in three levels (level 1: Environmental, Engineered, Host, Host Body-Site, Host Body Product, Infection, Condition, Climate). 55,882 strains (57%) have an isolation source.
- **Links.** Genome entries carry `INSDC accession` as `GCA_000568475` (no version suffix), plus BV-BRC and IMG ids. `GET /v2/sequence_genome/GCA_000568475` returned the strain id.
- **Access.** `https://api.bacdive.dsmz.de/v2/` (fetch by id, taxon, culture collection number, 16S or genome accession), no registration since February 2026; SPARQL at `https://sparql.dsmz.de/api/bacdive`; CC BY 4.0, commercial use by arrangement.
- **50+ query (run).**

  ```sparql
  PREFIX d: <https://purl.dsmz.de/schema/>
  SELECT ?sp (COUNT(?s) AS ?n) WHERE { ?s d:hasSpecies ?sp }
  GROUP BY ?sp HAVING (COUNT(?s) >= 50) ORDER BY DESC(?n)
  ```

  173 labels >= 50 strains (139 without "sp." placeholders), 33 >= 200, 14 >= 500. Restricted to strains with a genome (`?g a d:GenomeSequence ; d:describesStrain ?s`), only *Escherichia coli* (152) passes among named species.
- **Verdict.** A species with 500 NCBI genomes typically has a handful of BacDive strains, so it cannot label enough tips. The 3-level tag list is a ready-made target vocabulary for the existing normaliser prompt.
- Sources: https://bacdive.dsmz.de/about , https://api.bacdive.dsmz.de/ , https://bacdive.dsmz.de/isolation-sources

### EnteroBase

- **Holds.** Assemblies made from public short reads and user uploads, with MLST/cgMLST/HierCC. Public totals on the home page: *Salmonella* 833,908; *Escherichia/Shigella* 497,236; *Mycobacterium tuberculosis* 240,645; *Streptococcus* 189,318; *Enterococcus* 64,224; *Clostridioides* 41,529; *Vibrio* 28,052; *Helicobacter* 18,996; *Yersinia* 14,031; *Moraxella* 2,997 (total 1,930,936).
- **Habitat.** `source_niche`, `source_type`, `source_details` (curated from submitter text), country, year. Vocabulary page not found (404); structure taken from the API example.
- **Links.** **Unverified.** Tutorial text says records include accession codes pointing to the source data; the documented `straindata` example shows `secondary_sample_accession` and an internal `assembly_barcode`, no GCA.
- **Access.** API at `/api/v2.0/<db>/...` with HTTP Basic token. Token is per database and granted on email request. Terms: academic use; no downloading of unreleased entries; rMLST data not redistributable; commercial use needs a licence.
- **50+.** Needs login. After getting a token: `GET /api/v2.0/<db>/straindata?limit=...&only_fields=species,...` and group by species. Every genus above is far over 500 in total.
- **Verdict.** Useful for niche labels in 10 genera and as a draft-genome source. Requires registration, an access request and a mapping from EnteroBase barcodes to the genomes we tree. Not first.
- Sources: https://enterobase.warwick.ac.uk/ , https://enterobase.readthedocs.io/en/latest/api/api-getting-started.html , https://enterobase.readthedocs.io/en/latest/enterobase-terms-of-use.html

### AllTheBacteria

- **Holds.** 2,763,297 assemblies (release 0.2 plus increments 2024-08 and 2025-05) built uniformly from all INSDC bacterial isolate read sets. Short-read drafts, not closed genomes.
- **Habitat.** `ena_metadata.YYYYMMDD.tsv.gz`, a snapshot of ENA sample metadata. Columns not listed in the docs; expected to be the same INSDC free text (**unverified**).
- **Links.** Keyed by sample accession; scheme not stated on the pages read (**unverified**). These are mostly samples with no GCA assembly, which is the point.
- **Access.** OSF (https://osf.io/xv7q9/, metadata at https://osf.io/h7wzy/), AWS, `atb` CLI, SQLite. No login. Repository code is MIT; data licence not stated.
- **50+.** Not run. Download `species_calls.tsv.gz` from `Aggregated/Latest_2025-05/` and count rows per species with the HQ flag set.
- **Verdict.** The only source here that multiplies genomes per species (tens of thousands for common pathogens), but only if the pipeline takes drafts; Panaroo core-genome size and clone merging would need re-checking.
- Sources: https://allthebacteria.org/docs/ , https://github.com/AllTheBacteria/AllTheBacteria

### GTDB

- **Holds.** Release 232 (April 2026). Taxonomy and species clusters over NCBI assemblies; no sequences of its own.
- **Habitat.** `bac120_metadata.tsv.gz` (289 MB) repeats NCBI fields: `ncbi_isolation_source`, `ncbi_country`, `ncbi_genome_category`, `ncbi_assembly_level`.
- **Links.** `ncbi_genbank_assembly_accession`, `ncbi_biosample`.
- **Access.** Open files at https://data.gtdb.ecogenomic.org/releases/latest/ .
- **50+ query (run).** Column "No. clustered genomes" in `auxillary_files/sp_clusters.tsv`, bacteria only: 1,447 clusters >= 50, 348 >= 200, 123 >= 500 of 189,801. Includes MAGs and all assembly levels; filter the metadata file on `ncbi_assembly_level` and `ncbi_genome_category` to match the pipeline.
- **Verdict.** Use only if NCBI species names prove wrong for a target (GTDB splits or merges some NCBI species). Not needed to start.

### proGenomes

- **Holds.** v4: over 1.9 million genomes, more than 30,000 ANI species clusters.
- **Habitat.** Eight habitat subsets for download. In v3 the per-genome habitat came from keyword curation of PATRIC `habitat` / `isolation_source` / `disease` (187,808 of 907,388 genomes) and, per species cluster, from Microbe Atlas 16S matches. v4 method not stated on the pages read.
- **Verdict.** Coarser, older copy of what BV-BRC gives directly. Skip.
- Sources: https://progenomes.embl.de/ , https://progenomes.embl.de/download.cgi , https://academic.oup.com/nar/article/51/D1/D760/6835361

### JGI GOLD

- **Holds.** Catalogue of sequencing projects: 63,827 studies, 248,205 biosamples, 533,542 organisms. No sequence data.
- **Habitat.** Five-level controlled path (Ecosystem, Category, Type, Subtype, Specific Ecosystem), e.g. Environmental > Aquatic > Marine > Oceanic > Aphotic zone. The most structured vocabulary of all those surveyed.
- **Links.** GOLD imports projects from NCBI BioProject/BioSample; which accession columns the Excel dump carries is **unverified**.
- **Access.** Excel dumps at https://gold.jgi.doe.gov/downloads (whether a login is required was not confirmed). API at https://gold-ws.jgi.doe.gov needs ORCID login with multi-factor authentication. Usage policy: free for research, cite GOLD.
- **Verdict.** Worth a look only if a manual download of the organism Excel shows BioSample ids for our species.

### Earth Microbiome Project

- **Holds.** Community samples: 16S amplicon data for about 25,000 samples from 97 studies (release 1), and EMP500 with 16S/18S/ITS, shotgun metagenomes and metabolomics. No isolate genomes and no NCBI assembly links.
- **Habitat.** EMPO: `empo_1` (Free-living / Host-associated), `empo_2` (Saline, Non-saline, Animal, Plant, Fungus), `empo_3` (e.g. Animal distal gut, Plant rhizosphere, Water (saline)), mapped to ENVO. This is per sample, not per strain.
- **Access.** Qiita portal, FTP (`ftp.microbio.me/emp`), redbiom. Repository is BSD-3; data licence not stated.
- **Verdict.** 16S cannot separate ecotypes inside a species, and there are no strains to put on our tree. Not useful as a data source.
- Sources: https://earthmicrobiome.ucsd.edu/ , https://github.com/biocore/emp , https://earthmicrobiome.ucsd.edu/protocols-and-standards/empo/

### Checked and dropped, or not reachable

- **MGnify, Microbe Atlas.** Pages did not render for an automated fetch. Both are metagenome/16S resources without per-strain isolate records (**unverified** from the sites themselves).
- **Pathogenwatch.** Docs describe sign-in and no public data API. Not pursued.
- **IMG/M, ATCC Genome Portal, NCTC 3000, GlobDB.** Not fetched. All need a login or hold one or a few reference strains per species, so they cannot reach 50 strains (**unverified**).

## Recommendation

1. **BV-BRC, as a metadata join.** No key, one call per species, BioSample id on 99.9% of complete genomes, and it adds a curated `host_group` plus parsed country and year. The same API gives a species pick-list in one call. Smallest change: in `steps/niche_metadata.py`, fetch the species' rows, key by BioSample, and use BV-BRC values where the BioSample field is empty.
2. **NCBI Pathogen Detection, as a second metadata join.** Keyed by the exact `GCA_` accession the pipeline already uses, anonymous FTP, and it covers 128 groups including all three pilot species. It adds `epi_type` (clinical vs environmental), which BioSample alone does not give.
3. **PubMLST, per species where it has a database.** The only open source with controlled clinical-source fields (`tissue_source`, `primary_disease`). Do it third because it needs a species-to-database map, per-database field names, and a free account to see records after 2024.

For the species list itself, use the NCBI tally at the top (210 species at >= 50 chromosome/complete genomes), since that is what the pipeline can actually download. For more genomes per species, the options are AllTheBacteria or EnteroBase, both draft assemblies; that is a pipeline design change, not a metadata change.
