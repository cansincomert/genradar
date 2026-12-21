# GenRADAR

Gene Reranking Assessment by Depth, Agreement and Reference Selection in Rare Disease.

This repository holds the case-level results and the analysis code for the simulated-exome experiment of the manuscript. It recomputes every count, test and interval of that experiment from one data file.

## What the experiment compares

In 512 simulated exomes built from published cases, the reported gene is ranked by:

| Method | What it does |
|---|---|
| `exomiser` | Exomiser 15.1.0 alone |
| `shortlist` | Qwen3.6-27B reranks Exomiser's first five genes |
| `fusion` | Qwen3.6-27B, Gemma 4 31B and GLM-4.7-Flash each rank the full filtered variant table; the three lists are combined by reciprocal rank fusion |
| `borda` | the same three lists combined by Borda count |
| `qwen`, `gemma`, `glm` | one of the three models alone |
| `depth:N` | Qwen alone on a table of 5, 20, 50, 200 or all genes |

Each method ran twice: with Exomiser scores and inheritance `shown` to the models, and with them `hidden`.

## Run it

Python 3.9 or later and NumPy.

```
pip install -r requirements.txt
python reproduce.py
python -m unittest discover tests
```

`reproduce.py` prints the recall of every method, the paired comparison of shortlist and fusion, the split of the gain into recovery and reranking, the depth control, the fusion offsets, the agreement analysis and the ClinVar split. It takes a few seconds. The tests check the same numbers against the manuscript.

To use the functions directly:

```python
from genradar import load_cases, rank, recall

cases = load_cases()
ranks = [rank(c, "fusion", "shown", k=60) for c in cases]   # fusion with the conventional offset
print(recall(ranks), "of", len(cases), "correct first choices")
```

## Layout

| Path | Content |
|---|---|
| `data/cases.jsonl` | one line per case with the rankings of every method |
| `genradar/cases.py` | loads the cases and returns the rank of the reported gene under a method |
| `genradar/fusion.py` | reciprocal rank fusion and Borda count |
| `genradar/stats.py` | recall, MRR, exact McNemar test, case and gene bootstrap intervals, Wilson interval |
| `reproduce.py` | prints the results section by section |
| `prompts/` | the system and user prompts sent to the models, with the table left as a placeholder |
| `tests/` | unit tests of the functions and of the numbers in the manuscript |

## Data format

Each line of `data/cases.jsonl` is one case:

| Field | Meaning |
|---|---|
| `case` | identifier of the case in Phenopacket Store v0.1.27 |
| `gene` | the reported causal gene |
| `batch` | 1 for the first 146 cases, 2 for the 366 added later |
| `complete` | false for the ten cases that lost an inserted variant during filtering |
| `plp` | true if an inserted variant has a pathogenic or likely pathogenic ClinVar label |
| `year` | year of the source publication |
| `exomiser` | Exomiser's first five genes |
| `exomiser_rank` | Exomiser's rank of the reported gene, or null if it was not ranked |
| `shown`, `hidden` | the results of the two conditions |

Inside `shown` and `hidden`:

| Field | Meaning |
|---|---|
| `shortlist` | the five shortlist genes in the order the model returned |
| `voters` | the genes each of the three models named on the full table, in order |
| `depth` | rank of the reported gene at each list depth; 0 if it was not ranked; the key is missing if the call failed |

The file contains gene symbols and ranks only. It has no variant, phenotype or patient data.

## What is not here

- The inference pipeline and the simulated exomes. The exomes combine public 1000 Genomes backgrounds with variants from Phenopacket Store.
- The model answers beyond the ranked gene symbols.
- The other controls of the manuscript: row position, table layout, shortened phenotype descriptions, coded gene symbols, exomes without an inserted variant, the repeat run and the arbiter.
- The publication-holdout analysis of the phenotype matcher.

## Sources

Cases come from [Phenopacket Store v0.1.27](https://doi.org/10.5281/zenodo.20614899). Background genotypes come from the [International Genome Sample Resource](https://www.internationalgenome.org/).

## License and citation

The code is released under the MIT License. To cite this work, see `CITATION.cff`.
