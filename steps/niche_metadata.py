"""
Do ecotypes line up with where the genomes came from?

Reads ecotype_membership.csv from an EcoSim output folder, fetches each genome's
NCBI BioSample metadata, has Claude normalize the free-text host / isolation
source fields into a small set of labels, and tests ecotype x label association.

Writes into the EcoSim output folder:
  genome_metadata.csv           one row per genome: host, niche, country, year + the raw_* fields Claude saw
  ecotype_x_<variable>.csv      ecotype x category counts (host, niche, country, year, and each raw BioSample field)
  ecotype_niche_association.csv chi-squared, Cramer's V and permutation p-value per variable (contingency test)
With other delimitations (TreeCluster, fastbaps, PopPUNK, GMYC, MED ...; see delimitation.find_memberships),
the same tests for each of them beside EcoSim's ecotypes:
  method_niche_association.csv  one row per method and variable
  method_niche_crosstab.csv     method, variable, cluster, category, genomes

Needs ANTHROPIC_API_KEY.

  python steps/niche_metadata.py ecosim_output_dir "Streptococcus pyogenes"
"""
import argparse
import csv
import json
import random
import re
import subprocess
import tempfile
from collections import Counter
from math import sqrt
from pathlib import Path

try:
    from steps.dotenv import load_dotenv
    from steps.parsing import FULL_CORE_XML
except ImportError:  # run as a script: python steps/niche_metadata.py
    from dotenv import load_dotenv
    from parsing import FULL_CORE_XML

LLM_MODEL = "claude-opus-5"
# Fields Claude sees; country and year are parsed without it.
LLM_FIELDS = ("host", "host_disease", "isolation_source", "sample_type", "source_type",
              "env_broad_scale", "env_local_scale", "env_medium", "host_tissue_sampled", "host_body_site")
CHUNK = 200  # distinct field combinations per Claude request
PERMUTATIONS = 2000
UNKNOWN = "unknown"


class ClaudeRefused(RuntimeError):
    """Claude declined to label this species (it does for some select agents).
    labels: what the requests it did answer gave, so a refusal partway through keeps them."""

    def __init__(self, message, labels=None):
        super().__init__(message)
        self.labels = labels or {}


MISSING = {"", "missing", "not collected", "not provided", "not applicable", "unknown", "na", "n/a"}
# Every environmental parameter tested: Claude's labels, country, year and each raw BioSample field.
VARIABLES = ("host", "niche", "country", "year", *(f"raw_{k}" for k in LLM_FIELDS))
# The association tests and the counts behind them, which describe one run's ecotypes (and other methods' clusters).
NICHE_TABLES = ("ecotype_niche_association.csv", *(f"ecotype_x_{v}.csv" for v in VARIABLES),
                "method_niche_association.csv", "method_niche_crosstab.csv")


def load_membership(membership_csv):
    """Return (xml file used, {accession: ecotype}): the full-core run, else the most-genes replicate."""
    with open(membership_csv, newline="") as f:
        rows = list(csv.DictReader(f))
    files = {r["file"]: r for r in rows}
    if FULL_CORE_XML in files:
        chosen = FULL_CORE_XML
    else:  # ponytail: no full-core run, so use the replicate with the most genes (lowest trial on ties)
        chosen = max(files, key=lambda name: (int(files[name]["gene_count"] or 0), -int(files[name]["trial"] or 0)))
    return chosen, {r["taxon"]: r["ecotype"] for r in rows if r["file"] == chosen}


def fetch_biosamples(accessions):
    """Return {accession: {attribute: value}} from `datasets summary genome accession`."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as acc_file:
        acc_file.write("\n".join(accessions))
        acc_file.flush()
        out = subprocess.run(["datasets", "summary", "genome", "accession", "--inputfile", acc_file.name,
                              "--as-json-lines"], check=True, capture_output=True, text=True).stdout
    meta = {}
    for line in out.splitlines():
        record = json.loads(line)
        biosample = record.get("assembly_info", {}).get("biosample", {})
        meta[record["accession"]] = {a["name"]: a.get("value", "") for a in biosample.get("attributes", [])}
    return meta


def country_and_year(attrs):
    country = attrs.get("geo_loc_name", "").split(":")[0].strip()
    year = re.search(r"\b(1[89]|20)\d\d\b", attrs.get("collection_date", ""))
    return (UNKNOWN if country.lower() in MISSING else country), (year.group(0) if year else "")


def _llm_key(attrs):
    return tuple((k, attrs[k]) for k in LLM_FIELDS if attrs.get(k))


def label_with_claude(species, keys):
    """Return {key: (host, niche)} for each distinct tuple of (field, value) pairs. Lines an answer leaves
    out are asked for once more; records still without a label are reported, and are not in the result."""
    import anthropic  # only needed for this step

    client = anthropic.Anthropic()
    labels = {}
    chunks = [keys[start:start + CHUNK] for start in range(0, len(keys), CHUNK)]
    first_pass = len(chunks)
    refused = False
    for n, chunk in enumerate(chunks):
        vocabulary = sorted({niche for _, niche in labels.values()})
        lines = [f"{i}: " + ("; ".join(f"{k}={v}" for k, v in key) or "(no metadata)") for i, key in enumerate(chunk)]
        response = client.beta.messages.create(
            model=LLM_MODEL,
            max_tokens=16000,
            betas=["server-side-fallback-2026-07-01"],
            fallbacks="default",
            output_config={
                "effort": "low",
                "format": {"type": "json_schema", "schema": {
                    "type": "object",
                    "properties": {"labels": {"type": "array", "items": {
                        "type": "object",
                        "properties": {"id": {"type": "integer"}, "host": {"type": "string"},
                                       "niche": {"type": "string"}},
                        "required": ["id", "host", "niche"],
                        "additionalProperties": False,
                    }}},
                    "required": ["labels"],
                    "additionalProperties": False,
                }},
            },
            messages=[{"role": "user", "content": (
                f"These are NCBI BioSample metadata for {species} genomes, one distinct record per line.\n"
                "For each line give:\n"
                "- host: the host as a common lowercase name (human, cattle, chicken, pig, ...), "
                "'environment' if not from a host, or 'unknown'.\n"
                "- niche: where in or around the host the isolate came from, as a short lowercase label "
                "(e.g. blood, respiratory tract, skin/soft tissue, gastrointestinal, urogenital, food, soil, water). "
                "Use as few distinct labels as the data allow, about 10 at most, so they can be compared. "
                "Use 'unknown' when the fields are missing or say nothing about the source.\n"
                + (f"Reuse these niche labels where they fit: {', '.join(vocabulary)}\n" if vocabulary else "")
                + "Do not guess beyond what the fields say.\n\n" + "\n".join(lines)
            )}],
        )
        if response.stop_reason == "refusal":
            refused = True  # skip only this request; its records are not asked for again
            continue
        if response.stop_reason != "end_turn":
            raise RuntimeError(f"Claude stopped early: {response.stop_reason}")
        text = next(b.text for b in response.content if b.type == "text")
        for item in json.loads(text)["labels"]:
            if 0 <= item["id"] < len(chunk):
                labels[chunk[item["id"]]] = (item["host"].strip().lower() or UNKNOWN,
                                             item["niche"].strip().lower() or UNKNOWN)
        left_out = [key for key in chunk if key not in labels]
        if left_out and n < first_pass:
            chunks.append(left_out)  # asked for once more: the loop reaches this request after the others
    unlabelled = sum(key not in labels for key in keys)
    if unlabelled:
        print(f"Warning: {LLM_MODEL} gave no label for {unlabelled} of {len(keys)} metadata record(s), "
              "asked twice; their genomes are counted as unknown.")
    if refused:
        raise ClaudeRefused("Claude declined to label some of these records", labels)
    return labels


def chi2(pairs):
    """Chi-squared statistic of the contingency table built from (row, col) pairs."""
    n = len(pairs)
    cells = Counter(pairs)
    rows = Counter(r for r, _ in pairs)
    cols = Counter(c for _, c in pairs)
    return sum((cells[(r, c)] - rows[r] * cols[c] / n) ** 2 / (rows[r] * cols[c] / n)
               for r in rows for c in cols)


def association(ecotype_of, category_of, seed=42):
    """(n, ecotypes, categories, chi2, Cramer's V, permutation p) over genomes with a known category."""
    pairs = [(ecotype_of[a], category_of[a]) for a in ecotype_of if category_of.get(a, UNKNOWN) != UNKNOWN]
    n_rows = len({r for r, _ in pairs})
    n_cols = len({c for _, c in pairs})
    if n_rows < 2 or n_cols < 2:
        return len(pairs), n_rows, n_cols, None, None, None
    observed = chi2(pairs)
    # Permutation p-value: correct for the sparse tables small ecotypes give, where the chi2 approximation is not.
    rng = random.Random(seed)
    eco, cat = [r for r, _ in pairs], [c for _, c in pairs]
    hits = 0
    for _ in range(PERMUTATIONS):
        rng.shuffle(cat)
        hits += chi2(list(zip(eco, cat))) >= observed - 1e-9
    v = sqrt(observed / (len(pairs) * (min(n_rows, n_cols) - 1)))
    return len(pairs), n_rows, n_cols, round(observed, 3), round(v, 3), round((hits + 1) / (PERMUTATIONS + 1), 4)


def write_crosstab(path, ecotype_of, category_of):
    table = Counter((ecotype_of[a], category_of.get(a, UNKNOWN)) for a in ecotype_of)
    categories = sorted({c for _, c in table})
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ecotype"] + categories)
        for eco in sorted({e for e, _ in table}, key=lambda e: (len(e), e)):
            writer.writerow([eco] + [table[(eco, c)] for c in categories])


def _genomes(cluster_of):
    return {a: c for a, c in cluster_of.items() if a.startswith(("GCA_", "GCF_"))}


def _labelled_ecotypes(metadata_csv):
    """{accession: ecotype} as a genome_metadata.csv has it, or None when there is no such file to read."""
    try:
        with open(metadata_csv, newline="") as f:
            return {row["accession"]: row["ecotype"] for row in csv.DictReader(f)}
    except (OSError, KeyError):
        return None


def run_niche_analysis(ecosim_out_dir, species, labeler=label_with_claude, fetcher=fetch_biosamples,
                       memberships=None):
    """Run the whole step on one EcoSim output folder. Returns the association CSV path, or None.
    memberships: {method: membership csv} of other delimitations, tested against the same labels."""
    out = Path(ecosim_out_dir)
    membership_csv = out / "ecotype_membership.csv"
    if not membership_csv.exists():
        print(f"No {membership_csv.name} in {out}; skipping niche analysis.")
        return None
    xml_used, ecotype_of = load_membership(membership_csv)
    ecotype_of = _genomes(ecotype_of)
    outputs = (*NICHE_TABLES, "genome_metadata.csv")
    if _labelled_ecotypes(out / "genome_metadata.csv") != ecotype_of:
        # An earlier run's files describe other ecotypes: a failure below must not leave them.
        for name in (*outputs, *(p.name for p in out.glob("habitat_tree_*"))):  # habitat_tree.py's, same ecotypes
            (out / name).unlink(missing_ok=True)
        earlier = {}
    else:  # same ecotypes: its host and niche stand in for any record Claude refuses or leaves out below
        with open(out / "genome_metadata.csv", newline="") as f:
            earlier = {row["accession"]: (row["host"], row["niche"]) for row in csv.DictReader(f)}
    # Files for the ecotypes as they are now stay until this run has written its own (see the end): a failed
    # request to NCBI or Claude must not cost labels that were paid for, differ from one request to the next,
    # and are read by --adaptml and the interactive tree.
    others = {method: _genomes(load_membership(path)[1]) for method, path in (memberships or {}).items()}
    genomes = set(ecotype_of).union(*others.values())  # usually the same genomes; labelled once either way
    print(f"Niche analysis on {xml_used}: {len(ecotype_of)} genomes"
          + (f"; also {', '.join(others)} ({len(genomes)} genomes in all)" if others else ""))

    meta = fetcher(sorted(genomes))
    keys = sorted({_llm_key(meta.get(a, {})) for a in genomes})
    print(f"Asking {LLM_MODEL} to label {len(keys)} distinct metadata record(s)")
    try:
        labels = labeler(species, keys)
    except ClaudeRefused as exc:  # the raw fields need no labels; any other failure stops the step (see the end)
        print(f"Warning: {exc}. Their host and niche are taken from the earlier genome_metadata.csv, or left "
              f"'{UNKNOWN}'; country, year and the raw fields are still tested.")
        labels = exc.labels

    columns = {v: {} for v in VARIABLES}
    for acc in genomes:
        attrs = meta.get(acc, {})
        columns["host"][acc], columns["niche"][acc] = (labels.get(_llm_key(attrs))
                                                       or earlier.get(acc, (UNKNOWN, UNKNOWN)))
        columns["country"][acc], year = country_and_year(attrs)
        columns["year"][acc] = year or UNKNOWN
        for k in LLM_FIELDS:  # ponytail: raw text compared as-is (lowercased); "missing" etc. become unknown
            value = attrs.get(k, "").strip().lower()
            columns[f"raw_{k}"][acc] = UNKNOWN if value in MISSING else value
    # Written beside the results and moved in together once every table is there, so that neither a
    # failure above nor one in here leaves a mix of this run's files and an earlier run's.
    with tempfile.TemporaryDirectory(dir=out, prefix="niche_") as scratch:
        new = Path(scratch)
        with open(new / "genome_metadata.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["accession", "ecotype", "host", "niche", "country", "year", *(f"raw_{k}" for k in LLM_FIELDS)])
            for acc in sorted(ecotype_of):
                attrs = meta.get(acc, {})
                writer.writerow([acc, ecotype_of[acc], columns["host"][acc], columns["niche"][acc], columns["country"][acc],
                                 country_and_year(attrs)[1], *(attrs.get(k, "") for k in LLM_FIELDS)])

        with open(new / "ecotype_niche_association.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["variable", "ecotype_file", "genomes_with_data", "ecotypes", "categories",
                             "chi2", "cramers_v", "permutation_p"])
            for variable, category_of in columns.items():
                write_crosstab(new / f"ecotype_x_{variable}.csv", ecotype_of, category_of)
                stats = association(ecotype_of, category_of)
                writer.writerow([variable, xml_used, *stats])
                print(f"  {variable}: n={stats[0]}, V={stats[4]}, p={stats[5]}")
        if others:
            write_method_association(new, {"ecosim": ecotype_of, **others}, columns)
        for name in outputs:
            if (new / name).exists():
                (new / name).replace(out / name)
            else:  # the method tables, without other methods: an earlier run's hold statistics of its own labels
                (out / name).unlink(missing_ok=True)
    assoc_path = out / "ecotype_niche_association.csv"
    print(f"Saved {assoc_path}")
    if others:
        print(f"Saved {out / 'method_niche_association.csv'}")
    _habitat_along_the_tree(out)
    return assoc_path


def _habitat_along_the_tree(out):
    """The same association from the ecotypes up the tree (steps/habitat_tree.py), on the labels just written.
    An add-on to the tables above: a failure only warns."""
    try:
        try:
            from steps.habitat_tree import run_habitat_tree
        except ImportError:  # run as a script: python steps/niche_metadata.py
            from habitat_tree import run_habitat_tree
        run_habitat_tree(out)
    except Exception as exc:
        print(f"Warning: habitat association along the tree failed: {exc}")


def write_method_association(out, clusters, columns):
    """Each delimitation's clusters against each variable, side by side (method_niche_association.csv),
    and the counts behind them (method_niche_crosstab.csv), written into out.
    clusters: {method: {accession: cluster}}."""
    out = Path(out)
    with open(out / "method_niche_association.csv", "w", newline="") as f, \
            open(out / "method_niche_crosstab.csv", "w", newline="") as g:
        stats_out, table_out = csv.writer(f), csv.writer(g)
        stats_out.writerow(["method", "variable", "genomes_with_data", "clusters", "categories", "chi2", "cramers_v",
                            "permutation_p"])
        table_out.writerow(["method", "variable", "cluster", "category", "genomes"])
        for method, cluster_of in clusters.items():
            for variable, category_of in columns.items():
                stats = association(cluster_of, category_of)
                stats_out.writerow([method, variable, *stats])
                table = Counter((cluster_of[a], category_of.get(a, UNKNOWN)) for a in cluster_of)
                table_out.writerows([method, variable, c, cat, n] for (c, cat), n in sorted(table.items()))
            niche = association(cluster_of, columns["niche"])
            print(f"  {method}: {len(set(cluster_of.values()))} clusters over {len(cluster_of)} genomes; "
                  f"niche n={niche[0]}, V={niche[4]}, p={niche[5]}")
    return out / "method_niche_association.csv"


def _self_test():
    # Perfect association: ecotype 1 all blood, ecotype 2 all skin.
    eco = {f"GCA_{i}": "1" if i < 10 else "2" for i in range(20)}
    niche = {a: "blood" if e == "1" else "skin" for a, e in eco.items()}
    n, r, c, stat, v, p = association(eco, niche)
    assert (n, r, c, stat, v) == (20, 2, 2, 20.0, 1.0) and p < 0.01, (n, r, c, stat, v, p)
    # Unknowns are dropped; one category left means no test.
    assert association(eco, {a: "blood" if e == "1" else UNKNOWN for a, e in eco.items()})[3] is None
    # No association: each ecotype half blood, half skin.
    _, _, _, stat, v, p = association(eco, {a: "blood" if i % 2 else "skin" for i, a in enumerate(eco)})
    assert stat == 0 and v == 0 and p == 1
    assert country_and_year({"geo_loc_name": "United Kingdom: Scotland", "collection_date": "2018"}) == ("United Kingdom", "2018")
    assert country_and_year({"geo_loc_name": "missing", "collection_date": "not collected"}) == (UNKNOWN, "")
    # A labeler that fails (Claude refusing) still leaves the country, year and raw-field tests.
    import tempfile
    def refuse(species, keys):
        raise ClaudeRefused("Claude declined to label these records")
    with tempfile.TemporaryDirectory() as tmp:
        with open(Path(tmp) / "ecotype_membership.csv", "w", newline="") as f:
            csv.writer(f).writerows([["file", "ecotype", "taxon"], *(["full_core_genome_results.xml", e, a] for a, e in eco.items())])
        meta = {a: {"geo_loc_name": "Kenya" if e == "1" else "Peru", "host": "cattle"} for a, e in eco.items()}
        assert run_niche_analysis(tmp, "X", labeler=refuse, fetcher=lambda accs: meta)
        rows = {r["variable"]: r for r in csv.DictReader(open(Path(tmp) / "ecotype_niche_association.csv"))}
        assert rows["country"]["cramers_v"] == "1.0" and rows["niche"]["chi2"] == "", rows
    print("self-test passed")


if __name__ == "__main__":
    load_dotenv()  # as pipeline.py does: the key may be in the repo's .env
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ecosim_out_dir", nargs="?")
    parser.add_argument("species", nargs="?")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        _self_test()
    elif args.ecosim_out_dir and args.species:
        try:  # python -m steps.niche_metadata: also test the run's other delimitations
            from steps.delimitation import find_memberships
            out_dir = Path(args.ecosim_out_dir)
            others = find_memberships(out_dir.parent, out_dir)
        except ImportError:
            others = None
        run_niche_analysis(args.ecosim_out_dir, args.species, memberships=others)
    else:
        parser.error("give ecosim_out_dir and species, or --self-test")
