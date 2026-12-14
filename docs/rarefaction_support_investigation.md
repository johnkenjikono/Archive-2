# Why rarefaction support drops for large ecotypes

Investigation of the observation: "Weird rarefaction numbers for large ecotypes. Numbers go
down with more subsets. Less confidence in larger groups."

Nothing in the pipeline was changed. Scratch scripts and the per-comparison table are in
`/private/tmp/claude-501/s/516747494173/scratchpad/rarefaction_investigation/`
(`analyse.py`, `analyse2.py`, `outcomes.csv`); that folder is temporary.

## Short answer

1. **It is not an arithmetic bug.** Recomputing every cell of every `ecotype_support.csv`
   on disk from the raw EcoSim XML files reproduces the stored value (1,730 cells, 0 mismatches).
   The denominator is right (20 replicates per gene count everywhere), labels match, there are
   no stale files.
2. **The number is an all-or-nothing test.** An ecotype is "recovered" only if a subset run
   contains an ecotype with *exactly* the same members. One genome more or less, or the group
   cut in two, scores 0 for that run.
3. **Every subset run uses the same tree.** By design (the lab's `Rare.sh` protocol, README
   step 8) each subset's EcoSim run is given the one full core-genome tree; the subset only
   changes the *sequence length* EcoSim is told. So the subset runs cannot rearrange genomes.
   All they can do is cut the same tree into coarser or finer pieces. In 34,600
   ecotype-by-replicate comparisons across 7 species there was **not one** case of "a few
   strays": every miss was either a clean **split** (the ecotype cut into 2 or more whole
   sub-ecotypes) or a clean **lump** (the ecotype swallowed whole by a bigger one).
4. **Large ecotypes fail by being split; small ones fail by being lumped.** A singleton cannot
   be split, and a 25-genome clade has 23 internal branch points where a finer run can cut it.
   Pooled over all species (the "10 or more" row rests on only 12 ecotypes, 9 in *Serratia* and
   3 in *Legionella*; the other species have none that large):

   | Ecotype size (genomes EcoSim saw) | exact | split | lumped | strays |
   |---|---|---|---|---|
   | 1 | 65% | 0% | 35% | 0% |
   | 2-4 | 61% | 6% | 34% | 0% |
   | 5-9 | 62% | 20% | 18% | 0% |
   | 10 or more | 38% | 61% | 1% | 0% |

5. **Whether support goes down or up with gene count depends only on whether the subset runs
   are finer or coarser than the single full-core run they are compared with.** It is not a
   measure of "more genes, more information". In *Serratia* the full-core run is the second-coarsest
   of 101 runs (27 ecotypes; one 1-gene run gave 25; subsets give a median of 31 at 1 gene and 43-49 at 4-100 genes),
   so its big ecotypes are split more and more often as gene count rises. In *Legionella* it
   is the other way round (see below).

So the cause is mainly **(b) a strict-definition artifact** sitting on top of **(c) real method
behaviour** (EcoSim's granularity moves from run to run), not **(a)** a bug. Low support for a
large ecotype currently means "other runs usually cut this group into 3-5 sub-ecotypes", which
is very different from "this group is not real".

## What the code does

`steps/parsing.py`, `compare_to_full_core` (line 182):

- Reference = the ecotypes in `full_core_genome_results.xml` (lines 205-206).
- For each subset result, `sets` = its ecotypes as member sets; an ecotype is recovered if its
  exact member set is in `sets` (line 220). No partial credit.
- Support for gene count g = recovered runs / all parsed runs at g (line 269). Runs with a
  failed fit are included (documented); only unparseable XML is dropped.
- Members are clone representatives (the genomes EcoSim actually saw), not clone-expanded
  genomes. That is consistent on both sides, so clones do not distort the match. Note the
  `size` column therefore counts representatives, while the figures scale by distinct genomes.
- The outgroup is not in any ecotype and plays no part.

`steps/visualize_ecotypes.py` `load_rarefaction_support` (line 220) and
`steps/interactive_tree.py` (lines 78, 116-150) only read and display the `support_g<N>`
columns; they add no logic.

## Evidence from the real runs

Seven species folders have full results (Clostridium perfringens, Legionella pneumophila,
Pantoea agglomerans, Serratia marcescens, Staphylococcus pseudintermedius, Streptococcus suis,
Vibrio vulnificus). Listeria, Salmonella and Treponema have no EcoSim XML yet.

### All subset runs share one tree

In every species all 81 or 101 XML files contain the identical tree string. Only the
`length` attribute differs (about 500-1,000 bp for 1 gene, about 100,000 bp for 100 genes,
1.3-3.6 million for the full core).

### EcoSim is noisy even with identical input

In *Clostridium* two pairs of subset runs happen to have exactly the same length, so their
inputs are identical. They returned 56 vs 39 ecotypes, and 49 vs 36. The run-to-run spread in
ecotype count at one gene count is large everywhere (e.g. *Staphylococcus* 100 genes: 53 to
138; *Serratia* 4 genes: 29 to 55). The full-core reference is itself a single draw from this
noisy process.

### Serratia marcescens (the clearest case of the reported pattern)

Full core: 27 ecotypes (EcoSim's own confidence interval for the number of populations: 6 to 198).

| Genes | Median ecotypes in subset runs | Support, ecotypes of 10+ (n=9) | of which split | Support, ecotypes under 10 (n=18) |
|---|---|---|---|---|
| 1 | 31 | 0.64 | 33% | 0.99 |
| 4 | 46 | 0.39 | 61% | 1.00 |
| 6 | 49 | 0.28 | 72% | 1.00 |
| 20 | 43 | 0.31 | 69% | 1.00 |
| 100 | 43 | 0.36 | 64% | 1.00 |

What happened to the three largest ecotypes at 100 genes:

- Ecotype 8 (28 genomes): exact in 0 of 20 runs; split into 2 pieces in 5 runs and 3 pieces in 15.
- Ecotype 1 (25 genomes): exact in 1; split into 4 or 5 pieces in 18 runs.
- Ecotype 15 (22 genomes): exact in 3; split into 5, 7 or 8 pieces in 17 runs.

They were never mixed with outside genomes. Averaged over all nine large ecotypes, the best
overlap (Jaccard) with a subset ecotype is 0.69-0.91 depending on gene count; for the three
largest ecotypes above, whose "support" reads 0.00-0.15, it is about 0.4-0.65.

Support for big ecotypes tracks how close a run's ecotype count is to the reference:
runs within 5 ecotypes of 27 recover 77% of ecotypes of 5 or more; runs with 16 or more extra
ecotypes recover 31% (correlation about -0.95). The 1-gene runs score best simply because they are
the coarsest, like the full-core run, not because one gene is more informative.

### Legionella pneumophila (the opposite direction, same mechanism)

Full core: 43 ecotypes. Subset medians: 49, 48, 48, 56 at 1-20 genes, then 31.5 at 100 genes.

- Ecotype 38 (26 genomes): 0/20 at 1, 4, 6 and 20 genes (always split, into 6-14 pieces), then 20/20 at 100 genes.
- Ecotype 10 (19 genomes): 0/20 at 1-20 genes (split, mostly into 4-5 pieces), 17/20 at 100 genes.
- Meanwhile ecotypes of 5-9 drop to 0.48 at 100 genes because half of them are lumped (51%).

### Other species

- *Staphylococcus*: ecotypes of 5-9 genomes: 0.49, 0.67, 0.47, 0.33, 0.54 at 1/3/7/20/100 genes;
  split share rises 9% -> 66% at 20 genes as the median ecotype count goes 53 -> 80.5 (reference 58).
- *Clostridium*: ecotypes of 5-9: 0.74, 0.65, 0.71, 0.87; misses are mostly 2-way splits.
- *Streptococcus suis* and *Pantoea*: the reference is *finer* than the subsets (90 vs about 60;
  62 vs about 30), so here the small ecotypes and singletons have low support because they are
  lumped (Pantoea: 80% of singletons lumped at every gene count).
- A side effect of one shared tree: many ecotypes have identical support rows (e.g. *Clostridium*
  ecotypes 8, 13, 19 all read 0.35/0.30/0.15/0.65). Support values are not independent
  measurements; each run sets one overall granularity and many ecotypes rise or fall together.

## Which hypothesis

- **(a) Bug: no.** Values reproduce exactly; denominators, labels, clones and files are consistent.
- **(b) Strict definition: yes, this is why large ecotypes look bad.** Exact match gives zero
  credit to a clean split, and only large groups can be split.
- **(c) Method behaviour: yes, this sets the direction.** With a shared tree, gene count acts
  only through sequence length plus EcoSim's own run-to-run randomness, and shifts how finely
  the tree is cut. That shift is not monotonic and differs by species. "More genes should
  recover an ecotype better" does not apply to this design, because the subset's own sequences
  never reach EcoSim (only `--per-replicate-trees` would make gene sampling change the tree).

## Recommended change (not implemented)

Keep exact recovery, but report what happened in the misses, so a reader can tell "split into
sub-ecotypes" from "absorbed into a bigger one".

1. `steps/parsing.py`, `compare_to_full_core`:
   - Line 220: next to `recovered`, classify every full-core ecotype E against the replicate's
     ecotypes that touch it: `exact`; `split` (all touching ecotypes lie inside E; record the
     number of pieces); `lumped` (E lies inside one larger ecotype); `mixed` (anything else,
     which can only occur with `--per-replicate-trees`). Also record best Jaccard overlap.
     Store these in the replicate tuple (line 221).
   - Lines 262-270: add columns to `ecotype_support.csv` per gene count, with new prefixes so
     existing readers (which filter on `support_g`) keep working:
     `split_g<N>`, `lumped_g<N>`, `mixed_g<N>`, `pieces_g<N>` (median pieces when split),
     `jaccard_g<N>` (mean best overlap). Two easy-to-read derived figures:
     "kept together" = exact + lumped, and "kept pure" = exact + split.
   - Lines 234-239 and 245-256: optionally add mean split/lumped shares to
     `rarefaction_comparison.csv` and `rarefaction_by_gene_count.csv`.
2. `steps/visualize_ecotypes.py`: `load_rarefaction_support` (lines 220-246) to also load the new
   columns; in `plot_ecotype_summary` (cells drawn at lines 440-455) and `plot_ecotype_tracks`
   (lines 510-547) mark each cell's dominant miss type (for example a small "s" or "L", or a
   split/lumped two-tone cell) or colour by Jaccard instead of exact share.
3. `steps/interactive_tree.py` lines 116-150 (data) and 469 (the sentence "Recovered exactly
   in ..."): add "split into about k sub-ecotypes in X%, merged into a larger ecotype in Y%".
4. Wording: `README.md` lines 53, 551 and 606 and the header at `visualize_ecotypes.py` lines
   209-211 should say that subsets share the full-core tree, so support measures how stable
   EcoSim's *cut level* is, not agreement between gene samples.
5. Worth considering separately: the reference is one EcoSim run, and identical inputs gave 56
   vs 39 ecotypes. Running the full core several times (or choosing a consensus/median run as
   reference) would stop one unusually coarse or fine reference from driving every support value.
   `rarefaction_by_gene_count.csv` already shows the warning sign: when `median_ecotypes` is far
   from `full_core_ecotype_count`, support is being driven by granularity mismatch.

Tests that pin the current CSV layout: `steps/test_parsing.py` (around line 150),
`steps/test_interactive_tree.py`, `steps/test_visualize_ecotypes.py`.
