"""Run: python3 -m unittest discover -s scripts -p test_export_slides_pdf.py"""

import unittest
from pathlib import Path
import tempfile
from unittest.mock import patch

from export_slides_pdf import build_print_html, export_pdf, find_chrome


SOURCE = """<!doctype html><html><head><style>.stage { color:white }</style></head><body>
<div id="topbar">PRIVATE NAVIGATION</div><div id="deck">
<section id="s-first" class="slidewrap"><div class="stage"><section>
<p>Visible &amp; important<br>line two</p><img src="assets/plot.png">
<svg><defs><marker id="arrow"><path d="M0 0"/></marker></defs><text>A&#8594;B</text></svg>
</section></div><div class="hud">PRIVATE COUNTER</div>
<details class="notes" open><summary>Speaker notes</summary><div>SECRET NOTE</div></details></section>
<section id="s-appendix" class="slidewrap"><div class="stage"><section>Appendix</section></div></section>
<section id="s-backup" class="slidewrap"><div class="stage"><section>Backup</section></div></section>
</div><script>throw new Error('INTERACTIVE SCRIPT');</script></body></html>"""


class ExportTests(unittest.TestCase):
    def test_only_stages_are_included(self):
        html, count = build_print_html(SOURCE, "file:///project/slides/")
        self.assertEqual(count, 3)
        for private in ["PRIVATE NAVIGATION", "PRIVATE COUNTER", "SECRET NOTE", "INTERACTIVE SCRIPT"]:
            self.assertNotIn(private, html)
        for visible in ["Visible &amp; important<br>", 'src="assets/plot.png"', "A&#8594;B", '<path d="M0 0"/>']:
            self.assertIn(visible, html)
        self.assertIn('<base href="file:///project/slides/">', html)
        self.assertIn("@page { size:20in 11.25in; margin:0; }", html)

    def test_main_only_stops_before_divider(self):
        html, count = build_print_html(SOURCE, "file:///project/", main_only=True)
        self.assertEqual(count, 1)
        self.assertNotIn("Appendix", html)
        self.assertNotIn("Backup", html)

    def test_main_only_requires_divider(self):
        with self.assertRaisesRegex(ValueError, "no s-appendix divider"):
            build_print_html(SOURCE.replace('id="s-appendix"', 'id="other"'), "file:///", main_only=True)

    def test_missing_stages_fail(self):
        with self.assertRaisesRegex(ValueError, "No slide stages"):
            build_print_html("<html><head></head><body>No deck</body></html>", "file:///")

    def test_unclosed_stage_fails(self):
        with self.assertRaisesRegex(ValueError, "unclosed slide stage"):
            build_print_html('<section id="s-x" class="slidewrap"><div class="stage">', "file:///")

    def test_executable_slide_content_fails(self):
        with self.assertRaisesRegex(ValueError, "Executable scripts"):
            build_print_html(SOURCE.replace("Visible &amp; important", "<script>unsafe()</script>"), "file:///")

    def test_export_does_not_modify_source_or_include_notes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "index.html"
            output = root / "artifacts" / "slides.pdf"
            source.write_text(SOURCE, encoding="utf-8")

            def fake_render(printable, temporary, chrome, timeout):
                self.assertNotIn("SECRET NOTE", printable.read_text())
                self.assertNotIn("PRIVATE COUNTER", printable.read_text())
                return b"%PDF-1.4\nTEST ONLY"

            with patch("export_slides_pdf.render_pdf", side_effect=fake_render):
                count = export_pdf(source, output, "test-browser", main_only=False, timeout=10)
            self.assertEqual(count, 3)
            self.assertTrue(output.read_bytes().startswith(b"%PDF-"))
            self.assertEqual(source.read_text(), SOURCE)

    def test_invalid_render_does_not_overwrite_existing_pdf(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source, output = root / "index.html", root / "slides.pdf"
            source.write_text(SOURCE, encoding="utf-8")
            output.write_bytes(b"EXISTING")
            with patch("export_slides_pdf.render_pdf", return_value=b"not PDF"):
                with self.assertRaisesRegex(ValueError, "valid PDF"):
                    export_pdf(source, output, "test-browser", main_only=False, timeout=10)
            self.assertEqual(output.read_bytes(), b"EXISTING")

    def test_non_pdf_destination_fails(self):
        with self.assertRaisesRegex(ValueError, "end in .pdf"):
            export_pdf(Path("index.html"), Path("output.html"), "test-browser", main_only=False, timeout=10)

    def test_missing_browser_is_actionable(self):
        with patch("export_slides_pdf.shutil.which", return_value=None):
            with self.assertRaisesRegex(ValueError, "--chrome"):
                find_chrome("missing-browser")


if __name__ == "__main__":
    unittest.main()
