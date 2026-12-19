"""Exercise the saved comparison reports without writing or replacing HTML."""
import json
import unittest
from html.parser import HTMLParser
from pathlib import Path
from unittest.mock import patch

import generate_report as report


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.href = None
        self.urls = []
        self.proteins = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self.href = dict(attrs)["href"]
            self.urls.append(self.href)

    def handle_endtag(self, tag):
        if tag == "a":
            self.href = None

    def handle_data(self, text):
        for pid in report.ACCESSION.findall(text):
            self.proteins.append((pid, self.href))


class Reports(unittest.TestCase):
    root = Path(__file__).parent / "results"

    def test_published_comparisons(self):
        for ct, exact, total, seeds, boundary, gained in [
                ("NZ_AP046305.1", 61, 70, 101, 3804, 2286),
                ("NZ_AP046306.1", 65, 74, 106, 3888, 2294)]:
            with self.subTest(ct=ct):
                files = report.read_bundle(self.root / ct)
                base = f"results/{ct}"
                page = report.render(files, base)
                self.assertIn(f"{exact} of {total}", page)
                self.assertIn(f"{seeds} of {seeds}", page)
                self.assertEqual(page.count("<td>Split</td>"), 1)
                self.assertEqual(page.count("<td>Shorter</td>"), 7)
                self.assertEqual(page.count("<td>Seed change</td>"), 1)
                self.assertEqual(page.count('class="cut" title='), 9)
                self.assertIn(f'class="cut" title="Gene {boundary}"', page)
                self.assertIn(f"<td>{gained}</td><td><a", page)
                self.assertIn("6.45e-05", page)
                links = Links()
                links.feed(page)
                self.assertIn("WP_147661563.1", dict(links.proteins))
                self.assertIn("WP_342211884.1", dict(links.proteins))
                for pid, href in links.proteins:
                    self.assertEqual(href, "https://www.ncbi.nlm.nih.gov/protein/" + pid)
                for name in [*files, "SHA256SUMS"]:
                    self.assertIn(f"{base}/{name}", links.urls)

    def test_escaping_and_url_checks(self):
        files = report.read_bundle(self.root / "NZ_AP046306.1")
        page = report.render(files, "https://example.org/results/",
                             {"verification": "<script> WP_147661563.1 & text"})
        self.assertIn("&lt;script&gt;", page)
        self.assertNotIn("<script>", page)
        self.assertIn('href="https://example.org/results/islands.tsv"', page)
        for base in ["javascript:code", "//example.org", "/private", "a\nb"]:
            with self.assertRaises(ValueError):
                report.downloads(files, base)

    def test_integrity(self):
        root = self.root / "NZ_AP046305.1"
        with patch.object(Path, "read_bytes", return_value=b"corrupt"):
            with self.assertRaisesRegex(ValueError, "Checksum"):
                report.read_bundle(root)
        files = report.read_bundle(root)
        summary = json.loads(files["summary.json"])
        summary["reference_genes"] += 1
        files["summary.json"] = json.dumps(summary).encode()
        with self.assertRaisesRegex(ValueError, "reference_genes"):
            report.render(files, "data")

    def test_disjoint_and_merged_islands(self):
        old = {(9, 8): None, (6, 5): None, (3,): None}
        new = {(9, 8, 7, 6, 5): None, (1,): None}
        labels = [kind for _, _, kind in report.compare(old, new)]
        self.assertEqual(labels, ["Merged", "Merged", "Lost", "New"])
        self.assertEqual(list(report.compare({}, {})), [])


if __name__ == "__main__":
    unittest.main()
