"""Load the case-level rankings and look up the rank of the reported gene."""
import json
from pathlib import Path

from .fusion import borda, rrf

DATA = Path(__file__).resolve().parent.parent / "data" / "cases.jsonl"
VOTERS = ("qwen", "gemma", "glm")          # the three models that rank the full table
DEPTHS = ("5", "20", "50", "200", "all")   # list depths of the single-model control
CONDITIONS = ("shown", "hidden")           # Exomiser scores and inheritance shown or hidden


def load_cases(path=DATA, complete_only=True):
    """Read one case per line.

    complete_only=True keeps the 512 cases of the main analysis. False adds
    the ten cases that lost an inserted variant during filtering (522).
    """
    with open(path, encoding="utf-8") as f:
        cases = [json.loads(line) for line in f if line.strip()]
    return [c for c in cases if c["complete"]] if complete_only else cases


def position(gene, ranking):
    """1-based position of a gene in a ranked list, or None if it is absent."""
    return ranking.index(gene) + 1 if gene in ranking else None


def rank(case, method, condition="shown", k=0):
    """Rank of the reported gene under one method, or None.

    None means the gene was not ranked, or (depth control only) the call failed.

    method is one of:
      "exomiser"              Exomiser alone (the same in both conditions)
      "shortlist"             one model reranks Exomiser's first five genes
      "fusion"                three models on the full table, reciprocal rank fusion with offset k
      "borda"                 the same three lists combined by Borda count
      "qwen", "gemma", "glm"  one voter alone, scored on the genes it named
      "depth:N"               Qwen alone on a table of N genes, N in DEPTHS
    """
    gene, run = case["gene"], case[condition]
    if method == "exomiser":
        return case["exomiser_rank"]
    if method == "shortlist":
        return position(gene, run["shortlist"])
    if method in VOTERS:
        return position(gene, run["voters"][method])
    if method.startswith("depth:"):
        return run["depth"].get(method[6:]) or None   # 0 is stored when the gene was not ranked
    lists = [run["voters"][v] for v in VOTERS]
    if method == "fusion":
        return position(gene, rrf(lists, k))
    if method == "borda":
        return position(gene, borda(lists))
    raise ValueError(f"unknown method: {method}")


def first_choices(case, condition="shown"):
    """The gene each of the three voters ranked first (None for an empty answer)."""
    return [(case[condition]["voters"][v] or [None])[0] for v in VOTERS]
