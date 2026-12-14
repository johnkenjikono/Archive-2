# Genome and habitat-metadata databases: survey

Surveyed 2026-12-07. The pipeline needs two things from outside data:

- **(a) Genomes**: many whole genomes per bacterial species. Today these are GenBank assemblies at level Chromosome or Complete Genome, fetched with the NCBI `datasets` CLI (`pipeline.get_random_accessions`).
- **(b) Habitat labels**: where each strain was isolated (habitat, isolation source, host), to test whether ecotypes associate with habitats.

Every fact below was read from the cited page or from a live unauthenticated call to the cited endpoint on the survey date. Anything that could not be confirmed that way is marked **UNVERIFIED**. Counts change daily.

## Summary

| Database | Whole genomes? | (a) More genomes per species | (b) Habitat labels | Access | Licence |
|---|---|---|---|---|---|
| NCBI GenBank + BioSample (current source) | Yes | Baseline | Free text, already in the `datasets` report | CLI/API, no auth | No stated restriction |
| NCBI Pathogen Detection | Yes (mostly drafts) | High for covered pathogens, drafts only | High: `epi_type`, `host`, `isolation_source` | HTTPS/FTP, no auth | None stated |
| BV-BRC (was PATRIC) | Yes (mostly GenBank copies) | Low | High: `host_group`, `isolation_source`, `habitat` | API, no auth for public data | UNVERIFIED |
| ENA Portal API | Yes (same INSDC assemblies) | None new | Raw MIxS fields in one bulk TSV | API, no auth | EBI terms, no added restriction |
| BacDive | No (links to genomes) | None | High quality, few strains per species | API, no auth since Feb 2026 | CC BY 4.0 |
| JGI GOLD | No (metadata only) | None | Best controlled vocabulary (5 levels) | Excel dumps; API needs ORCID token | Free for research, no named licence |
| JGI IMG/M | Yes | Low | Via GOLD | UNVERIFIED (site down) | UNVERIFIED |
| proGenomes v4 | Yes (QC-filtered NCBI subset) | None new | Coarse 8-class labels | HTTP files, no auth | Academic and non-commercial only |
| EnteroBase | Yes (drafts from SRA reads) | High for 10 genera, drafts, gated | Medium: niche vocabulary, noisy | API token by request | Academic only, restrictive |
| PubMLST / BIGSdb | Yes (drafts) | Medium for covered species | Low to medium, clinical | REST; account for data after 2024 | Restrictive for data from 2025 |
| AllTheBacteria | Yes (2.76 M drafts) | Largest multiplier, drafts only | None of its own | AWS S3 / OSF, no auth | MIT |
| GTDB | Taxonomy over NCBI genomes | None new; useful for QC | Weak (NCBI passthrough, no host) | Files and API, no auth | CC BY-SA 4.0 |
| NCTC 3000 | Yes (about 690 closed) | Marginal, already in GenBank | Fair | ENA/NCBI, no auth | INSDC |
| MGnify | Mostly MAGs | Poor | Catalogue-level biome only | API/FTP, no auth | EBI terms |
| ATCC Genome Portal | Yes | None (paywalled) | None | Paid API | No redistribution: exclude |
| Earth Microbiome Project | No (16S, metagenomes) | None | None per strain; EMPO vocabulary only | FTP/Zenodo/Qiita, no auth | None stated |
| Microbe Atlas | No (16S OTUs) | None | Species-level only | File downloads | UNVERIFIED |
| Omnicrobe, NMDC, BakRep, Pasteur BIGSdb, Pathogenwatch | See below | None | Marginal or unverified | | |

## The four databases named in the request

### Earth Microbiome Project

- **Holds**: community samples, not isolate genomes. Release 1 is 16S amplicon data: 27,751 samples in 97 studies, 23,828 after QC (ftp://ftp.microbio.me/emp/release1/about_mapping_files.md). EMP500 adds 16S/18S/ITS, shotgun metagenomics and metabolomics (https://github.com/biocore/emp). EMP500 size (880 samples, 19 environments, Shaffer et al. 2022, doi:10.1038/s41564-022-01266-x) was read from a search snippet only: **UNVERIFIED**.
- **Habitat metadata**: EMPO, a three-level controlled ontology linked to ENVO (https://earthmicrobiome.ucsd.edu/protocols-and-standards/empo/). Level 1: Free-living, Host-associated, Control, Unknown. Level 2: Saline, Non-saline, Animal, Plant, Fungus. Level 3: for example Soil, Water, Sediment, Animal distal gut, Plant rhizosphere. Labels are per sample, not per strain.
- **Access**: no auth. FTP ftp://ftp.microbio.me/emp/release1/, Zenodo https://zenodo.org/record/890000, Qiita and redbiom (https://earthmicrobiome.ucsd.edu/data-and-code/).
- **Licence**: none stated; citation of Thompson et al. 2017 requested.
- **Verdict**: (a) none. (b) none directly. EMPO is a candidate target vocabulary for binning free-text isolation sources.

### BV-BRC (successor to PATRIC)

- **Holds**: whole genomes, mostly mirrored from GenBank and re-annotated. Live API count for Bacteria: 1,384,724 genome records, of which 71,368 Complete, 1,230,833 WGS, 65,412 deprecated, 15,510 plasmid. Records carry `assembly_accession` (GCA) and `biosample_accession`, so they join to what the pipeline already downloads.
- **Habitat metadata** (bacterial records with a value, live API): `isolation_source` 1,049,523 (free text), `isolation_country` 1,138,388, `geographic_group` 979,713, `host_name` 754,245, `host_common_name` 627,679, `host_group` 627,059 (harmonised: Human 410,682, Nonhuman mammal 110,712, Plant 27,129, Avian 23,991; has case-variant duplicates), `habitat` 412,845. Also `collection_year`, `geographic_location`.
- **Access**: https://www.bv-brc.org/api/ with RQL queries. The API docs say public data currently needs no token, though this may change (https://www.bv-brc.org/api/doc/). Worked without auth:
  `curl -H "Accept: application/json" "https://www.bv-brc.org/api/genome/?and(eq(species,Listeria%20innocua),eq(isolation_source,*))&select(genome_id,assembly_accession,isolation_source,host_group,isolation_country)&limit(4)"`
- **UNVERIFIED** (the docs site returned a Cloudflare challenge): the `p3-*` CLI, the FTP layout, registration rules, and the licence and citation policy. A search result quotes the BV-BRC documentation page "Data Management and Sharing" as saying all public data is freely available without restriction on its use; the page itself could not be opened (HTTP 403), so this is not confirmed.
- **Scale check**: *Listeria innocua* has 180 records, 18 Complete.
- **Verdict**: (a) low, the same GenBank assemblies. (b) high: the best single bulk source of semi-harmonised host and isolation fields, keyed by GCA accession.

### BacDive (DSMZ)

- **Holds**: strain-level phenotype and isolation records for culture-collection strains: 102,187 strains, 22,126 type strains (https://bacdive.dsmz.de/). No genomes of its own; each record links INSDC, BV-BRC and IMG genome accessions.
- **Habitat metadata**: section "Isolation, sampling and environmental information". Free text: `sample type`, `host species`, `geographic location`, `country`, `continent`, `isolation date`. Controlled three-level tags (`Cat1/Cat2/Cat3`), for example #Environmental > #Aquatic > #Marine. Level-1 tags: Environmental, Engineered, Host, Host Body-Site, Host Body Product, Infection, Condition, Climate (https://bacdive.dsmz.de/isolation-sources). How many strains carry tags or genome links: **UNVERIFIED**.
- **Access**: https://api.bacdive.dsmz.de/ with `/v2/fetch/{id}`, `/v2/taxon/{genus}/{species}`, and a reverse lookup by assembly, `/v2/sequence_genome/GCA_006094295`. The site says registration is no longer required from February 2026; an unauthenticated `curl https://api.bacdive.dsmz.de/v2/fetch/24493` returned JSON. Python and R clients and a SPARQL endpoint exist.
- **Licence**: CC BY 4.0 (site footer).
- **Scale check**: `/v2/taxon/Listeria/innocua` returns 31 strains.
- **Verdict**: (a) none. (b) high quality, low coverage: a gold-standard vocabulary and a check on reference strains, not a source of labels for hundreds of genomes per species.

### EnteroBase (Warwick)

- **Holds**: genomes assembled from SRA short reads plus user uploads, with MLST/cgMLST typing, for ten databases. Strain counts from the home page (https://enterobase.warwick.ac.uk/), 1,920,986 in total: Salmonella 833,039; Escherichia/Shigella 489,082; *M. tuberculosis* 240,565; Streptococcus 189,246; Enterococcus 63,906; Clostridioides 41,092; Vibrio 28,036; Helicobacter 18,996; Yersinia 14,027; Moraxella 2,997. Assembly counts as distinct from strain counts: **UNVERIFIED**.
- **Habitat metadata**: Source Niche / Source Type / Source Details, Collection Date, Location, Disease (https://enterobase.readthedocs.io/en/latest/features/metadata-fields.html). Niche is a controlled list: Aquatic, Companion Animal, Environment, Feed, Food, Human, Laboratory, Livestock, Poultry, Wild Animal, ND. The list, and how it is assigned, are on https://enterobase.readthedocs.io/en/latest/pipelines/backend-metaparser.html: Niche and Type were assigned by a Naive Bayes classifier over BioSample text, with about 80% accuracy in 2015 falling to about 60% in 2018. Whether that classifier is still the one in use: **UNVERIFIED** (the page does not say).
- **Access**: https://enterobase.warwick.ac.uk/api/v2.0 with a token. Needs an account plus per-database API access requested by email with a stated purpose; an unauthenticated call returned 401. The docs say the API is not meant for bulk dumps (https://enterobase.readthedocs.io/en/latest/api/about-the-api.html).
- **Terms** (https://enterobase.warwick.ac.uk/terms): academic use only; uploaded assemblies are private to the submitter for up to 12 months; unreleased entries may not be downloaded or published; rebuilding an EnteroBase-like database needs a licence.
- **Verdict**: (a) high for its genera (many SRA-only isolates never assembled in GenBank), but draft assemblies and gated access. (b) medium: a convenient niche vocabulary, but the labels are machine-assigned and noisy.

## Other databases evaluated

### NCBI GenBank and BioSample (the current source)

- **Scale** (live `https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/2/dataset_report`): 3,704,577 GenBank bacterial assemblies, 108,932 at Chromosome or Complete level.
- **Habitat metadata**: each genome report embeds `assembly_info.biosample.attributes` (name/value pairs such as `isolation_source`, `host`, `geo_loc_name`, `collection_date`, `lat_lon`, `env_broad_scale`) and the BioSample `package`. Confirmed on `https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_017363655.2/dataset_report`. Free text; which fields exist depends on the package, and many are empty.
- **Access**: `datasets summary genome taxon "<species>" --as-json-lines`, no auth.
- **Verdict**: (a) baseline. (b) the raw labels for every genome the pipeline downloads are already in the response it requests; they need harmonising, not a new source.

### NCBI Pathogen Detection

- **Holds**: GenBank assemblies plus SRA-only isolates assembled by NCBI, clustered by SNP, in about 122 organism groups (https://ftp.ncbi.nlm.nih.gov/pathogen/Results/). The help page says "over 2.5 million" isolates (https://www.ncbi.nlm.nih.gov/pathogens/pathogens_help/); no exact count was read.
- **Metadata**: `Results/<group>/latest_snps/Metadata/PDG*.metadata.tsv`. Columns include `asm_acc`, `asm_level`, `biosample_acc`, `isolation_source`, `host`, `host_disease`, `epi_type`, `IFSAC_category`, `source_type`, `ontological_term`, `geo_loc_name`, `lat_lon`, `collection_date`, `attribute_package`. `isolation_source` and `host` are as submitted. `epi_type` is derived from the BioSample package: clinical or environmental/other (https://www.ncbi.nlm.nih.gov/pathogens/pathogens_help/). Definitions of `source_type` and `ontological_term`: **UNVERIFIED**.
- **Access**: HTTPS/FTP, no auth. **Licence**: none stated.
- **Scale check**: the *Listeria innocua* file lists 2,173 isolates (BV-BRC: 180), of which 25 are at Chromosome or Complete Genome level. `epi_type` there is environmental/other for 1,260, clinical for 25 and NULL for 888 (41%), so the label is missing for many isolates. No Pantoea group exists.
- **Verdict**: (a) high for the covered pathogens, but most extra isolates are drafts, not Chromosome/Complete. (b) high: `epi_type` is a ready binary label, keyed by assembly accession.

### ENA Portal API

- **Endpoint**: `https://www.ebi.ac.uk/ena/portal/api/search?result=assembly&query=tax_tree(<taxid>)&fields=...&format=tsv`, no auth.
- **Fields** (from `/returnFields`): `isolation_source`, `host`, `host_scientific_name`, `host_tax_id`, `host_body_site`, `broad_scale_environmental_context`, `local_environmental_context`, `environmental_medium`, `country`, `lat`, `lon`, `collection_date`, `assembly_level`, `culture_collection`. Submitter-supplied; "missing" is common.
- **Verdict**: (a) none new. (b) the simplest way to pull raw habitat fields for a whole species as one TSV.

### PubMLST / BIGSdb

- **Holds**: isolate records with provenance, allele/ST calls and uploaded contigs: 2,088,371 isolates, 1,489,121 genomes, over 130 species or genus databases (https://pubmlst.org/).
- **Habitat metadata**: defined per database. Neisseria has `country`, `continent`, `year`, `disease`, `source`, `epidemiology`. Clinical-epidemiology oriented.
- **Access**: https://rest.pubmlst.org/ (https://bigsdb.readthedocs.io/en/latest/rest.html). Anonymous access works but is limited to data submitted up to 2024-12-31; newer data needs an account and API key or OAuth.
- **Terms** (https://pubmlst.org/terms-conditions): data from 2025-01-01 is for non-commercial academic or public-health use, with no redistribution or aggregation into other databases.
- **Verdict**: (a) medium for covered species, drafts. (b) low to medium.

### AllTheBacteria

- **Holds**: all INSDC bacterial isolate short-read data to May 2025, uniformly assembled: 2,763,297 assemblies (https://allthebacteria.org/docs/overview/). That these are Illumina draft assemblies (Shovill) comes from a search summary of the preprint: **UNVERIFIED** on the docs pages.
- **Metadata**: species calls (sylph, GTDB taxonomy), CheckM2, and a raw ENA metadata snapshot. No curated habitat.
- **Access**: no auth. `s3://allthebacteria-assemblies/<SAMPLE_ID>.fa.gz` (`--no-sign-request`), OSF https://osf.io/h7wzy/. **Licence**: MIT (https://registry.opendata.aws/allthebacteria/).
- **Verdict**: (a) the largest increase available, often 10 to 100 times more strains per species, but only if the pipeline accepts draft assemblies. (b) join to BioSample/ENA yourself.

### GTDB

- **Holds**: a taxonomy and species clustering over RefSeq/GenBank genomes. Release R232 (April 2026): 878,998 bacterial genomes in 189,801 species clusters (https://gtdb.ecogenomic.org/stats/r232).
- **Metadata**: `bac120_metadata.tsv.gz` has `ncbi_isolation_source`, `ncbi_country`, `ncbi_lat_lon`, `ncbi_assembly_level`, CheckM quality. Copies of NCBI values; no host column.
- **Access**: https://data.gtdb.ecogenomic.org/releases/latest/ and https://gtdb-api.ecogenomic.org, no auth. **Licence**: CC BY-SA 4.0.
- **Verdict**: (a) no new genomes; useful for checking that an NCBI species is one genomic species and for quality filtering. (b) weak.

### JGI GOLD and IMG/M

- **GOLD holds**: metadata only: 533,528 organisms, 248,205 biosamples, 642,831 sequencing projects (https://gold.jgi.doe.gov/).
- **Habitat metadata**: a curated five-level path, Ecosystem > Ecosystem Category > Ecosystem Type > Ecosystem Subtype > Specific Ecosystem, with top level Environmental, Host-associated or Engineered (https://gold.jgi.doe.gov/ecosystem_classification).
- **Access**: daily Excel dumps at https://gold.jgi.doe.gov/downloads (whether a login is needed, and which columns join to NCBI accessions: **UNVERIFIED**). The API at https://gold-ws.jgi.doe.gov needs an ORCID login and an offline token; an unauthenticated call returned 403.
- **Licence**: free for research, citation requested, no named licence (https://gold.jgi.doe.gov/usagepolicy).
- **IMG/M**: https://img.jgi.doe.gov/ showed an outage notice on the survey date. Genome counts, login and download rules: **UNVERIFIED**.
- **Verdict**: (a) low. (b) the best controlled habitat vocabulary found; coverage of the pipeline's genomes is unknown until the dump is joined.

### proGenomes v4

- **Holds**: about 1.9 million QC-filtered, consistently annotated NCBI genomes from over 30,000 species (https://progenomes.embl.de/).
- **Habitat metadata**: per-genome labels taken from BV-BRC for 379,068 genomes, plus species-level labels from Microbe Atlas (https://academic.oup.com/nar/article/54/D1/D852/8328542). Classes seen in the download file names: aquatic, aquatic_freshwater, aquatic_sediment_mud, disease_associated, food_associated, host_associated, host_plant_associated, soil. A v4 per-isolate habitat table was not found on the download page: **UNVERIFIED** that one exists.
- **Access**: HTTP files, no auth (https://progenomes.embl.de/download.cgi). **Licence**: free for academic and non-commercial use.
- **Verdict**: (a) none new. (b) a ready-made coarse vocabulary, but derived from BV-BRC, so going to BV-BRC directly is better.

### NCTC 3000

- **Holds**: PacBio genomes of NCTC strains: 2,228 assemblies published, about a third complete (https://www.culturecollections.org.uk/products/bacteria-and-mycoplasmas/nctc-3000-project/). ENA project PRJEB6403 returned 2,238 assemblies, 689 complete. 2,149 have a non-blank `isolation_source`, but 1,254 of those are placeholders ("not available: to be reported later", "not collected", "not known"), leaving 895 with a real value.
- **Verdict**: (a) marginal: already in GenBank, one to a few per species. (b) fair for the 40% with a real value, historical clinical strains.

### MGnify

- **Holds**: metagenome analyses and biome-specific genome catalogues, mostly MAGs: 19 catalogues, 56,782 species-level genomes (https://www.ebi.ac.uk/metagenomics/api/v1/genome-catalogues).
- **Access**: REST API and FTP, no auth.
- **Verdict**: (a) poor: fragmented MAGs, built around one representative per species. (b) biome at catalogue level only.

### ATCC Genome Portal

- **Holds**: ATCC's own reference assemblies (https://genomes.atcc.org/). Downloads and the API are for paying members. The data use agreement forbids sharing data with third parties or placing it in a multi-user database (https://www.atcc.org/policies/product-use-policies/data-use-agreement).
- **Verdict**: exclude.

### Microbe Atlas

- **Holds**: 16S OTU profiles from 2,056,412 public samples, with extracted environment keywords (https://microbeatlas.org/landing, https://microbeatlas.org/download). No genomes. Licence and label set: **UNVERIFIED**.
- **Verdict**: (a) none. (b) species-level only; 16S cannot separate ecotypes within a species. Usable as a check on where a species occurs.

### Others, briefly

- **Omnicrobe** (INRAE): text-mined taxon-to-habitat relations on the OntoBiotope ontology. The site timed out; everything about it is **UNVERIFIED**. Species-level labels at best.
- **NMDC** (https://api.microbiomedata.org/biosamples): 27,473 metagenome biosamples with ENVO-coded MIxS fields. No isolate genomes.
- **BakRep** (https://bakrep.computational.bio): searchable annotated draft assemblies built on the 661k set. Current scale, API and licence: **UNVERIFIED**.
- **Institut Pasteur BIGSdb** (https://bigsdb.pasteur.fr/): the sister site of PubMLST, same software. Hosts, among others, the *Klebsiella pneumoniae* species complex, *Listeria monocytogenes*, Bordetella, the *Corynebacterium diphtheriae* complex, *Escherichia coli*, Leptospira and Yersinia. The home page says registration is mandatory for data curated after 2025-01-01 and that data should not be redistributed. Isolate counts and metadata fields: **UNVERIFIED**. Same verdict as PubMLST.
- **Pathogenwatch** (https://pathogen.watch/): public genomes and collections with typing and AMR predictions for selected pathogens; viewing is anonymous, downloading genomes needs sign-in. Genome counts, metadata fields and licence: **UNVERIFIED**. A draft-assembly source for clinical pathogens, not a habitat source.

## Recommendation, in order

1. **NCBI BioSample attributes from the `datasets` report.** Zero new dependencies: the labels for every downloaded genome are already in the JSON the pipeline requests. Keep `isolation_source`, `host`, `geo_loc_name`, `collection_date` and the BioSample package per accession.
2. **BV-BRC genome API.** One unauthenticated query per species returns `host_group`, `host_name`, `isolation_source`, `habitat` and `isolation_country` keyed by GCA accession. `host_group` is the only harmonised host label available in bulk. Check the licence before redistributing (unverified here).
3. **NCBI Pathogen Detection metadata TSV.** For the pathogen species it covers, `epi_type` gives a clinical versus environmental label with no text parsing. It also lists the draft isolates that would enlarge a species if drafts were accepted.
4. **A fixed target vocabulary for binning the free text**: EnteroBase's niche list or the GOLD top levels (Host-associated / Environmental / Engineered), checked against BacDive's curated tags for the strains BacDive covers (CC BY 4.0, no auth).
5. **AllTheBacteria**, only if the pipeline is extended to accept draft assemblies. It is the one source that changes genome counts by an order of magnitude, and its licence is permissive. For complete genomes there is no source larger than GenBank; lowering the per-species threshold (see `species_50to99.csv`) adds species, not strains.

Not worth integrating: Earth Microbiome Project, Microbe Atlas, MGnify and NMDC (no isolate genomes); ATCC (redistribution barred); EnteroBase and PubMLST as genome sources (drafts, registration, and terms that restrict reuse), though EnteroBase's vocabulary is useful; GTDB and proGenomes as sources (both repackage NCBI), though GTDB is useful for species-boundary checks.
