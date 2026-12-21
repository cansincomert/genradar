"""Check the functions on small inputs and the data against the numbers in the paper.

usage: python -m unittest discover tests
"""
import unittest

from genradar import (borda, first_choices, gene_interval, load_cases, mcnemar_exact, mrr, paired_counts,
                      paired_interval, rank, recall, rrf, wilson)

CASES = load_cases()


def ranks(method, condition="shown", k=0, cases=CASES):
    """Rank of the reported gene in every case under one method."""
    return [rank(c, method, condition, k) for c in cases]


class Functions(unittest.TestCase):
    def test_rrf_weights_first_places(self):
        """With offset 0 two first places beat three second places; offset 60 reverses it."""
        lists = [["A", "B"], ["A", "B"], ["C", "B"]]
        self.assertEqual(rrf(lists, k=0)[0], "A")
        self.assertEqual(rrf(lists, k=60)[0], "B")

    def test_borda_scales_to_list_length(self):
        """A gene first in a long list outscores a gene first in a short one."""
        self.assertEqual(borda([["A", "B", "C"], ["B", "A"]])[0], "A")

    def test_scores(self):
        """Recall counts hits; MRR gives zero to an unranked gene."""
        self.assertEqual(recall([1, 2, None, 6], k=5), 2)
        self.assertAlmostEqual(mrr([1, 2, None, 4]), (1 + 0.5 + 0.25) / 4)
        self.assertEqual(paired_counts([1, 1, 2, None], [1, 3, 1, None]), (1, 1, 1, 1))

    def test_tests_and_intervals(self):
        """Known values of the exact test and the Wilson interval."""
        self.assertAlmostEqual(mcnemar_exact(9, 26), 0.0060, places=4)
        self.assertEqual(mcnemar_exact(5, 5), 1.0)
        low, high = wilson(26, 200)
        self.assertEqual((round(low, 1), round(high, 1)), (9.0, 18.4))


class PaperNumbers(unittest.TestCase):
    def test_case_set(self):
        """512 cases, 222 genes, two batches."""
        self.assertEqual(len(CASES), 512)
        self.assertEqual(len({c["gene"] for c in CASES}), 222)
        self.assertEqual(sum(c["batch"] == 1 for c in CASES), 146)
        self.assertEqual(len(load_cases(complete_only=False)), 522)

    def test_first_rank_recall(self):
        """Correct first choices of each method, scores shown and hidden."""
        expected = {"exomiser": (359, 359), "shortlist": (470, 477), "fusion": (487, 476), "borda": (473, 449),
                    "qwen": (485, 478), "gemma": (481, 459), "glm": (439, 386)}
        for method, counts in expected.items():
            self.assertEqual((recall(ranks(method)), recall(ranks(method, "hidden"))), counts, method)
        self.assertEqual((recall(ranks("exomiser"), 5), recall(ranks("fusion"), 5)), (498, 508))

    def test_primary_comparison(self):
        """Shortlist against fusion with scores shown: 9 lost, 26 gained, both intervals."""
        a, b = ranks("shortlist"), ranks("fusion")
        losses, gains, both, neither = paired_counts(a, b)
        self.assertEqual((losses, gains, both, neither), (9, 26, 461, 16))
        low, high = paired_interval(512, losses, gains)
        self.assertEqual((round(low, 2), round(high, 2)), (1.17, 5.66))
        diff, low, high = gene_interval([c["gene"] for c in CASES], a, b, seed=1)
        self.assertEqual((round(diff, 2), round(low, 2), round(high, 2)), (3.32, 0.82, 5.94))

    def test_hidden_comparison(self):
        """With scores hidden the two methods are level: 25 lost, 24 gained."""
        self.assertEqual(paired_counts(ranks("shortlist", "hidden"), ranks("fusion", "hidden"))[:2], (25, 24))

    def test_recovery(self):
        """Seven of the 26 gains come from the 14 cases outside the shortlist."""
        outside = [c for c in CASES if c["exomiser_rank"] is None or c["exomiser_rank"] > 5]
        self.assertEqual(len(outside), 14)
        self.assertEqual(recall(ranks("fusion", cases=outside)), 7)
        self.assertEqual(recall(ranks("fusion", "hidden", cases=outside)), 10)

    def test_fusion_offset(self):
        """Recall@1 falls as the offset grows."""
        self.assertEqual([recall(ranks("fusion", k=k)) for k in (0, 1, 5, 10, 60)], [487, 481, 475, 475, 473])
        self.assertEqual([recall(ranks("fusion", "hidden", k)) for k in (0, 1, 5, 10, 60)], [476, 468, 454, 448, 443])

    def test_depth(self):
        """Five genes and the full table give the same number of correct first choices."""
        done = [c for c in CASES if "all" in c["shown"]["depth"]]
        self.assertEqual((len(done), recall(ranks("depth:all", cases=done)), recall(ranks("depth:5"))), (511, 481, 481))

    def test_agreement(self):
        """18 of the 25 fusion errors fall in the 83 cases where the voters disagree."""
        split = [c for c in CASES if len(set(first_choices(c))) > 1]
        self.assertEqual(len(split), 83)
        self.assertEqual(len(split) - recall(ranks("fusion", cases=split)), 18)

    def test_clinvar(self):
        """368 cases have a labeled inserted variant; fusion is correct in 351 of them."""
        labeled = [c for c in CASES if c["plp"]]
        self.assertEqual((len(labeled), recall(ranks("fusion", cases=labeled)), recall(ranks("shortlist", cases=labeled))),
                         (368, 351, 345))


if __name__ == "__main__":
    unittest.main()
