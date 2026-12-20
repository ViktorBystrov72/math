"""Offline fixtures for the Collatz literature index."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import check_rstation as check

PAPERS = check.API + "/papers?limit=100&sort=new"
POSTS = check.API + "/posts?limit=100&sort=new"
SECOND = PAPERS + "&cursor=2"


def paper(n, version=1):
    return dict(number=n, version=version, problem_name="collatz", author="A",
                published_at="2026-11-01T00:00:00Z", standing="accepted",
                title="A title with a tab\tand a newline\nα",
                paper_id=f"collatz_{n}", url=f"/problems/collatz/papers/{n}/v{version}")


def fixture():
    post = dict(post_number=4, revision=1, author="B", title="A reply",
                created_at="2026-11-01T00:00:00Z", deleted=False, comment_count=1,
                problem_name="collatz", path="/r/collatz/posts/4", post_id="abcd")
    return {check.API: dict(papers_count=2, posts_count=1),
            PAPERS: dict(items=[paper(3)], has_more=True, next=SECOND),
            SECOND: dict(items=[paper(1)], has_more=False),
            POSTS: dict(items=[post], has_more=False)}


class TestCatalog(unittest.TestCase):
    def setUp(self):
        self.data = fixture()

    def snapshot(self):
        return check.download(self.data.__getitem__)

    def test_pagination_gaps_and_tsv(self):
        index = self.snapshot()
        self.assertEqual(set(index), {("paper", 3), ("paper", 1), ("post", 4)})
        with TemporaryDirectory() as folder:
            path = Path(folder) / "index.tsv"
            check.save(index, path)
            self.assertEqual(index, check.load(path))
            self.assertEqual(check.render(index), path.read_text(encoding="utf-8"))

    def test_diff_includes_existing_items(self):
        old = self.snapshot()
        self.data[SECOND]["items"] = [paper(1, 2)]
        self.data[POSTS]["items"][0]["comment_count"] += 1
        self.data[PAPERS]["items"] = [paper(9)]
        diff = list(check.changes(old, self.snapshot()))
        self.assertEqual(len(diff), 4)
        self.assertIn("revision '1' -> '2'", diff[0])
        self.assertTrue(diff[1].startswith("- paper 3 "))
        self.assertTrue(diff[2].startswith("+ paper 9 "))
        self.assertIn("comments '1' -> '2'", diff[3])

    def test_reject_incomplete_or_repeated_page(self):
        self.data[PAPERS]["has_more"] = False
        with self.assertRaises(ValueError):
            self.snapshot()
        self.data[PAPERS]["has_more"] = True
        self.data[SECOND]["items"] = [paper(3)]
        with self.assertRaises(ValueError):
            self.snapshot()

    def test_reject_bad_next_before_fetch(self):
        for link in (PAPERS, POSTS, "https://example.org/fake", ""):
            with self.subTest(link=link), self.assertRaises(ValueError):
                self.data[PAPERS]["next"] = link
                self.snapshot()

    def test_reject_link_mismatch(self):
        self.data[SECOND]["items"][0]["version"] += 1
        with self.assertRaises(ValueError):
            self.snapshot()

    def test_reject_count_change(self):
        def changing_get(url):
            if url == POSTS:
                self.data[check.API]["posts_count"] += 1
            return self.data[url]
        with self.assertRaisesRegex(ValueError, "counts changed"):
            check.download(changing_get)


if __name__ == "__main__":
    unittest.main()
