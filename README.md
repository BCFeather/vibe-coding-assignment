# GapMap

A structural-coverage checkup for protein lists.

Paste UniProt accessions or gene symbols; GapMap reports how much of each protein actually has
experimental coordinates, where the unresolved stretches are, and whether another PDB entry
already covers them. Built as a single static HTML file with no build step and no backend —
every query goes straight from the browser to public APIs.

## Why

The PDB holds ~264,000 entries; UniProtKB holds ~154 million sequences. The same protein is often
spread across dozens of overlapping fragments, and the largest single chain may cover only a
small slice of the sequence. For anyone holding a candidate list — from a pull-down, a
differential expression run, a structural genomics shortlist — the practical questions are:

1. Which of these proteins are actually worth chasing structurally?
2. Where exactly are the holes, and are they inside the construct or outside it?
3. Can the holes be filled by borrowing coordinates from another entry?
4. Which gaps are likely intrinsic disorder and probably never solvable?

## What it computes

| Metric | Definition |
| --- | --- |
| Best single-structure coverage | Longest UniProt span among all PDB entries, divided by sequence length |
| Any-structure coverage | Union of all entry spans, divided by sequence length |
| Unresolved gaps | For the best entry, the complement of modelled residues (PDBe `polymer_coverage`, mapped to UniProt numbering) |
| Borrowable gaps | Gaps covered by at least half of their length by another PDB entry |
| Puzzle set | Greedy interval cover: the fewest entries that reach 95% of the sequence |
| AF composition | AlphaFold DB global pLDDT and the four confidence buckets |

## Prior art

This is not a new database. The per-protein view is already covered, and better:

- **PDBe-KB aggregated views** — all PDB entries for a UniProt accession on one sequence track, with modelled/unobserved residues, domains and MobiDB disorder.
- **MobiDB** — PDB-derived missing residues plus disorder prediction across ~150M sequences.
- **DisProt** — manually curated intrinsic disorder.
- **Perdigão et al., PNAS 2015** — ~43% of Swiss-Prot residues fall in the "dark" region unreachable by experiment or homology modelling.
- **AlphaFold DB** — ~261M predicted models.

GapMap only adds the batch/triage step: many proteins at once, with gap-level bookkeeping and
a mosaicking suggestion.

## Files

```
index.html            the whole app (inline CSS/JS, data snapshot embedded)
data/fetch_atlas.py   rebuilds the snapshot from UniProt / PDBe / AlphaFold
data/atlas.json       snapshot used by the 图谱 (atlas) tab
```

## Rebuilding the snapshot

```bash
cd data && python3 fetch_atlas.py    # writes atlas.json, caches responses in /tmp/gapmap_cache
```

Then inline `atlas.json` into the `#atlas-data` script tag of `index.html`.

## Limitations

- Coverage is computed at segment level: very small unmodelled loops inside a mapped segment are not counted separately.
- No homology models, no side-chain completeness, no ensemble or conformational compatibility checks.
- AlphaFold numbers are whole-sequence aggregates, not per-gap local pLDDT.
- Tags, fusion partners and crystal-packing truncations all show up as gaps.

## Deploy

Open `index.html` directly, or enable GitHub Pages on this repository (root, `main`).
