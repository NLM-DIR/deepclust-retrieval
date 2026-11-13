import unittest
from tools.build_project_report import split_sections


class ReportSectionTests(unittest.TestCase):
    def test_preserves_section_content_and_ignores_fenced_headings(self):
        text='---\ntitle: "Report"\n---\nIntro\n<p><strong>Contents</strong></p>\n# A\nAlpha\n```\n# B\n```\n## Detail\nDetails\n# B\nBeta\n'
        entries=[dict(id='a',title='Part A',start='# A'),dict(id='b',title='Part B',start='# B')]
        meta,intro,parts=split_sections(text,entries)
        self.assertEqual(intro,'Intro');self.assertEqual(len(parts),2)
        self.assertIn('## Detail\nDetails',parts[0][1]);self.assertIn('```\n# B\n```',parts[0][1])
        self.assertEqual(parts[1][1],'# Part B\n\nBeta')
        with self.assertRaisesRegex(ValueError,'source order'):split_sections(text,list(reversed(entries)))
