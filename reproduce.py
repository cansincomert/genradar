"""Recompute the simulated-exome results of the paper from data/cases.jsonl.

usage: python reproduce.py
"""
from genradar import (CONDITIONS, DEPTHS, VOTERS, first_choices, gene_interval, hit, load_cases,
                      mcnemar_exact, mrr, paired_counts, paired_interval, rank, recall, wilson)


def ranks(cases, method, condition, k=0):
    """Rank of the reported gene in every case under one method."""
    return [rank(c, method, condition, k) for c in cases]


def share(k, n):
    """Format a count as 'k/n (x.x%)'."""
    return f"{k}/{n} ({100 * k / n:.1f}%)"


def heading(text):
    """Print a section title."""
    print(f"\n{text}\n{'-' * len(text)}")


def recall_table(cases):
    """Recall@1, Recall@5 and MRR of every method, in both conditions."""
    heading("Recall of each method")
    for condition in CONDITIONS:
        print(f"scores {condition}")
        for method in ("exomiser", "shortlist", "fusion", "borda") + VOTERS:
            r = ranks(cases, method, condition)
            print(f"  {method:10s} R@1 {share(recall(r), len(r)):18s} R@5 {share(recall(r, 5), len(r)):18s} MRR {mrr(r):.3f}")


def compare(label, cases, a, b, condition, k=1, seed=1):
    """One paired comparison: counts, difference, exact p and both intervals."""
    ra, rb = ranks(cases, a, condition), ranks(cases, b, condition)
    losses, gains, both, _ = paired_counts(ra, rb, k)
    n = len(cases)
    low, high = paired_interval(n, losses, gains)
    _, g_low, g_high = gene_interval([c["gene"] for c in cases], ra, rb, k, seed)
    print(f"  {label:26s} n={n}  {both + losses} vs {both + gains}  lost {losses:2d} gained {gains:2d}  "
          f"diff {(gains - losses) * 100 / n:+.2f}  cases [{low:+.2f}, {high:+.2f}]  "
          f"genes [{g_low:+.2f}, {g_high:+.2f}]  p={mcnemar_exact(losses, gains):.3f}")


def paired_section(cases, processed):
    """Shortlist against fusion: main set, the two batches, all processed cases, Recall@5."""
    heading("Shortlist against fusion (difference in percentage points, 95% intervals)")
    for condition in CONDITIONS:
        print(f"scores {condition}")
        compare("main set, Recall@1", cases, "shortlist", "fusion", condition, seed=1)
        compare("first batch", [c for c in cases if c["batch"] == 1], "shortlist", "fusion", condition, seed=1)
        compare("second batch", [c for c in cases if c["batch"] == 2], "shortlist", "fusion", condition, seed=2)
        compare("all processed cases", processed, "shortlist", "fusion", condition, seed=3)
        compare("main set, Recall@5", cases, "shortlist", "fusion", condition, k=5, seed=4)


def partition_section(cases):
    """Split the gain into recovery from outside the shortlist and reranking within it."""
    heading("Recovery and reranking")
    groups = (("Exomiser first", lambda r: r == 1), ("Exomiser second to fifth", lambda r: hit(r, 5) and r > 1),
              ("outside the shortlist", lambda r: not hit(r, 5)))
    for condition in CONDITIONS:
        print(f"scores {condition}")
        for name, belongs in groups:
            sub = [c for c in cases if belongs(c["exomiser_rank"])]
            print(f"  {name:26s} cases {len(sub):3d}  shortlist {recall(ranks(sub, 'shortlist', condition)):3d}  "
                  f"fusion {recall(ranks(sub, 'fusion', condition)):3d}")
        inside = [c for c in cases if hit(c["exomiser_rank"], 5)]
        losses, gains, _, _ = paired_counts(ranks(cases, "shortlist", condition), ranks(cases, "fusion", condition))
        in_losses, in_gains, _, _ = paired_counts(ranks(inside, "shortlist", condition), ranks(inside, "fusion", condition))
        recovered = gains - in_gains
        print(f"  gains {gains} = {recovered} recovered + {in_gains} corrected; losses {losses}")
        print(f"  recovery {recovered * 100 / len(cases):+.2f}, reranking {(in_gains - losses) * 100 / len(cases):+.2f}")
        compare("within the shortlist", inside, "shortlist", "fusion", condition, seed=5)


def depth_section(cases):
    """One model, one table format, five list depths."""
    heading("List depth (Qwen alone)")
    for condition in CONDITIONS:
        print(f"scores {condition}")
        for depth in DEPTHS:
            done = [c for c in cases if depth in c[condition]["depth"]]       # drops a failed call
            r = ranks(done, f"depth:{depth}", condition)
            print(f"  {depth:>3s} genes  R@1 {share(recall(r), len(r)):18s} R@5 {share(recall(r, 5), len(r))}")
        both = [c for c in cases if "5" in c[condition]["depth"] and "all" in c[condition]["depth"]]
        compare("all genes against five", both, "depth:5", "depth:all", condition, seed=6)


def fusion_section(cases):
    """Fusion offset, Borda count, and fusion against its best single voter."""
    heading("Fusion rule")
    for condition in CONDITIONS:
        print(f"scores {condition}")
        for k in (0, 1, 5, 10, 60):
            r = ranks(cases, "fusion", condition, k)
            losses, gains, _, _ = paired_counts(ranks(cases, "fusion", condition), r)
            print(f"  offset {k:2d}  R@1 {share(recall(r), len(r)):18s} R@5 {recall(r, 5)}  against offset 0: lost {losses}, gained {gains}")
        compare("fusion against Qwen voter", cases, "qwen", "fusion", condition, seed=7)


def agreement_section(cases):
    """Where the fusion errors fall when the three voters agree or disagree."""
    heading("Agreement and fusion errors")
    for condition in CONDITIONS:
        rows = [(first_choices(c, condition), not hit(rank(c, "fusion", condition)), c["exomiser"][0]) for c in cases]
        errors = sum(wrong for _, wrong, _ in rows)
        rules = (("all three agree", lambda f, e: len(set(f)) == 1),
                 ("they disagree", lambda f, e: len(set(f)) > 1),
                 ("at least two agree", lambda f, e: len(set(f)) < 3),
                 ("all three and Exomiser", lambda f, e: set(f) == {e}))
        print(f"scores {condition}: {errors} fusion errors")
        for name, rule in rules:
            picked = [wrong for f, wrong, e in rows if rule(f, e)]
            print(f"  {name:24s} cases {len(picked):3d}  errors {sum(picked):2d}")
        split = sum(wrong for f, wrong, _ in rows if len(set(f)) > 1)
        low, high = wilson(split, errors)
        print(f"  share of errors in cases with disagreement: {share(split, errors)}, 95% interval {low:.1f}-{high:.1f}%")


def clinvar_section(cases):
    """Recall@1 by whether an inserted variant has a pathogenic or likely pathogenic ClinVar label."""
    heading("ClinVar label of the inserted variants")
    for condition in CONDITIONS:
        print(f"scores {condition}")
        for name, flag in (("with a P/LP label", True), ("without", False)):
            sub = [c for c in cases if c["plp"] is flag]
            print(f"  {name:18s} cases {len(sub)}  " + "  ".join(
                f"{m} {recall(ranks(sub, m, condition))}" for m in ("exomiser", "shortlist", "fusion")))


def main():
    """Print every section."""
    cases, processed = load_cases(), load_cases(complete_only=False)
    genes = [c["gene"] for c in cases]
    print(f"{len(cases)} cases in the main set, {len(processed)} processed, {len(set(genes))} genes, "
          f"{sum(genes.count(g) > 1 for g in set(genes))} genes with more than one case")
    recall_table(cases)
    paired_section(cases, processed)
    partition_section(cases)
    depth_section(cases)
    fusion_section(cases)
    agreement_section(cases)
    clinvar_section(cases)


if __name__ == "__main__":
    main()
