"""Combine several ranked gene lists into one."""


def rrf(rankings, k=0):
    """Reciprocal rank fusion.

    Each list gives a gene 1 / (k + rank). The paper fixes k = 0, which weights
    first places heavily; k = 60 is the usual convention. Ties keep the order in
    which genes were first seen, so the order of `rankings` matters.
    """
    score = {}
    for ranking in rankings:
        for r, gene in enumerate(ranking, start=1):
            score[gene] = score.get(gene, 0.0) + 1.0 / (k + r)
    return sorted(score, key=score.get, reverse=True)


def borda(rankings):
    """Borda count. A list of n genes gives n - rank points, so each list is
    scaled to its own length. Ties are broken as in rrf."""
    score = {}
    for ranking in rankings:
        n = len(ranking)
        for r, gene in enumerate(ranking, start=1):
            score[gene] = score.get(gene, 0) + n - r
    return sorted(score, key=score.get, reverse=True)
