#!/usr/bin/env python3
"""Export slides only, without changing the presentation HTML.

Run from the project root:
    python3 scripts/export_slides_pdf.py
    python3 scripts/export_slides_pdf.py --main-only

Use the project's Python environment (or prefix with uv run --locked).
Requires Chrome/Chromium and websocket-client, already in the locked Jupyter environment.
The default output is under artifacts/presentations/ (ignored by Git).
Google Fonts require network access; unavailable fonts use browser fallbacks.
"""

from __future__ import annotations

import argparse
import base64
from html import escape
from html.parser import HTMLParser
from pathlib import Path
import json
import re
import shutil
import subprocess
import tempfile
import time
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_HTML = ROOT / "slides/beyond_drach/index.html"
VOID_TAGS = frozenset(
    "area base br col embed hr img input link meta param source track wbr".split()
)
PRINT_CSS = """
@page { size:20in 11.25in; margin:0; }
:root { --slide-w:1920px !important; }
html, body {
  width:1920px !important; height:auto !important;
  margin:0 !important; padding:0 !important;
  print-color-adjust:exact !important;
  -webkit-print-color-adjust:exact !important;
}
#deck {
  display:block !important; width:1920px !important; height:auto !important;
  padding:0 !important; margin:0 !important; overflow:visible !important;
}
#deck > section.slidewrap {
  display:block !important; width:1920px !important; height:1080px !important;
  min-height:0 !important; padding:0 !important; margin:0 !important;
  break-inside:avoid; break-after:page;
}
#deck > section.slidewrap:last-child { break-after:auto; }
.stage {
  width:1920px !important; height:1080px !important; aspect-ratio:auto !important;
  border-radius:0 !important; box-shadow:none !important; overflow:hidden !important;
}
.stage > section { transform:none !important; }
#topbar, .hud, details.notes { display:none !important; }
"""


class StageExtractor(HTMLParser):
    """Keep only slide stages; notes and presentation controls never enter the PDF DOM."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=False)
        self.stages: list[tuple[str, str]] = []
        self.slide_id = ""
        self.depth = 0
        self.parts: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        values = dict(attrs)
        classes = (values.get("class") or "").split()
        if self.depth:
            self.parts.append(self.get_starttag_text())
            self.depth += tag not in VOID_TAGS
        elif tag == "section" and "slidewrap" in classes:
            self.slide_id = values.get("id") or ""
        elif tag == "div" and "stage" in classes and self.slide_id:
            self.parts = [self.get_starttag_text()]
            self.depth = 1

    def handle_endtag(self, tag: str) -> None:
        if self.depth:
            self.parts.append(f"</{tag}>")
            self.depth -= 1
            if self.depth == 0:
                self.stages.append((self.slide_id, "".join(self.parts)))
                self.parts = []

    def handle_startendtag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if self.depth:
            self.parts.append(self.get_starttag_text())

    def handle_data(self, data: str) -> None:
        if self.depth:
            self.parts.append(data)

    def handle_entityref(self, name: str) -> None:
        self.handle_data(f"&{name};")

    def handle_charref(self, name: str) -> None:
        self.handle_data(f"&#{name};")

    def handle_comment(self, data: str) -> None:
        if self.depth:
            self.parts.append(f"<!--{data}-->")


def build_print_html(source: str, base_uri: str, *, main_only: bool = False) -> tuple[str, int]:
    parser = StageExtractor()
    parser.feed(source)
    parser.close()
    if parser.depth:
        raise ValueError("An unclosed slide stage prevents safe PDF export")
    stages = parser.stages
    if main_only:
        divider = next((i for i, (name, _) in enumerate(stages) if name == "s-appendix"), None)
        if divider is None:
            raise ValueError("Cannot select main slides: no s-appendix divider was found")
        stages = stages[:divider]
    if not stages:
        raise ValueError("No slide stages found in the source HTML")
    head = re.search(r"<head\b[^>]*>(.*?)</head\s*>", source, re.I | re.S)
    if head is None:
        raise ValueError("Source HTML has no head containing the slide styles")
    # Prevent the temporary file's directory from changing image/font URL resolution.
    styles = re.sub(r"<base\b[^>]*>", "", head.group(1), flags=re.I)
    styles = re.sub(r"<script\b[^>]*>.*?</script\s*>", "", styles, flags=re.I | re.S)
    body = "\n".join(
        f'<section id="{escape(name, quote=True)}" class="slidewrap">{stage}</section>'
        for name, stage in stages
    )
    if re.search(r"<script\b", body, re.I):
        raise ValueError("Executable scripts inside a slide stage are not supported")
    document = (
        '<!doctype html><html lang="en"><head>'
        f'<base href="{escape(base_uri, quote=True)}">{styles}'
        f'<style>{PRINT_CSS}</style></head><body><div id="deck">{body}</div></body></html>'
    )
    return document, len(stages)


def find_chrome(explicit: str | None) -> str:
    candidates = [explicit] if explicit else [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        "google-chrome", "google-chrome-stable", "chromium", "chromium-browser",
    ]
    for candidate in candidates:
        if candidate:
            executable = shutil.which(candidate)
            if executable:
                return executable
    raise ValueError("Chrome/Chromium not found; install it or pass --chrome /path/to/browser")


def render_pdf(printable: Path, temporary: Path, chrome: str, timeout: float) -> bytes:
    try:
        import websocket
    except ImportError as error:
        raise ValueError("Use the project environment: uv run --locked python scripts/export_slides_pdf.py") from error
    deadline = time.monotonic() + timeout
    profile = temporary / "chrome-profile"
    log = (temporary / "chrome.log").open("w+b")
    browser = subprocess.Popen([
        chrome, "--headless", "--disable-gpu", "--no-first-run", "--no-default-browser-check",
        "--disable-background-networking", "--remote-debugging-port=0",
        "--allow-file-access-from-files", f"--user-data-dir={profile}", "about:blank",
    ], stdout=subprocess.DEVNULL, stderr=log)
    connection = None
    try:
        port_file = profile / "DevToolsActivePort"
        while not port_file.exists():
            if browser.poll() is not None or time.monotonic() >= deadline:
                raise ValueError("Chrome did not start its local rendering interface")
            time.sleep(0.05)
        port = int(port_file.read_text().splitlines()[0])
        with urlopen(f"http://127.0.0.1:{port}/json/list", timeout=5) as response:
            pages = json.load(response)
        page = next(item for item in pages if item["type"] == "page")
        connection = websocket.create_connection(page["webSocketDebuggerUrl"], timeout=10, suppress_origin=True)
        request_id = 0

        def call(method: str, params: dict | None = None) -> dict:
            nonlocal request_id
            request_id += 1
            this_id = request_id
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise ValueError("PDF export exceeded its timeout")
            connection.settimeout(remaining)
            connection.send(json.dumps({"id": this_id, "method": method, "params": params or {}}))
            while True:
                message = json.loads(connection.recv())
                if message.get("id") == this_id:
                    if "error" in message:
                        raise ValueError(f"Chrome rendering error: {message['error']}")
                    return message.get("result", {})

        def evaluate(expression: str):
            result = call("Runtime.evaluate", {"expression": expression, "returnByValue": True, "awaitPromise": True})
            if "exceptionDetails" in result:
                raise ValueError(f"Slide rendering error: {result['exceptionDetails']}")
            return result["result"].get("value")

        call("Page.enable")
        call("Emulation.setEmulatedMedia", {"media": "print"})
        call("Emulation.setDeviceMetricsOverride", {"width": 1920, "height": 1080, "deviceScaleFactor": 1, "mobile": False})
        navigation = call("Page.navigate", {"url": printable.as_uri()})
        if navigation.get("errorText"):
            raise ValueError(f"Cannot load temporary print layout: {navigation['errorText']}")
        while not evaluate("document.readyState === 'complete'"):
            if time.monotonic() >= deadline:
                raise ValueError("Slide assets did not finish loading before the timeout")
            time.sleep(0.05)
        assets = evaluate("""(async () => {
            await document.fonts.ready;
            await Promise.all([...document.images].map(image => image.decode()));
            return {missing:[...document.images].filter(image => !image.naturalWidth).map(image => image.src)};
        })()""")
        if assets["missing"]:
            raise ValueError(f"Missing slide figures: {assets['missing']}")
        result = call("Page.printToPDF", {
            "printBackground": True, "displayHeaderFooter": False, "preferCSSPageSize": True,
            "paperWidth": 20, "paperHeight": 11.25,
            "marginTop": 0, "marginBottom": 0, "marginLeft": 0, "marginRight": 0,
        })
        return base64.b64decode(result["data"], validate=True)
    except Exception as error:
        log.flush()
        log.seek(max(0, log.tell() - 1500))
        detail = log.read().decode("utf-8", errors="replace")
        raise ValueError(f"{error}\nChrome diagnostic tail: {detail}") from error
    finally:
        if connection is not None:
            try:
                connection.send(json.dumps({"id": 999999, "method": "Browser.close"}))
            except Exception:
                pass
            connection.close()
        try:
            browser.wait(timeout=3)
        except subprocess.TimeoutExpired:
            browser.terminate()
            try:
                browser.wait(timeout=3)
            except subprocess.TimeoutExpired:
                browser.kill()
                browser.wait(timeout=3)
        log.close()


def export_pdf(source: Path, output: Path, chrome: str, *, main_only: bool, timeout: float) -> int:
    if output.suffix.lower() != ".pdf":
        raise ValueError("The output path must end in .pdf")
    if source.resolve() == output.resolve():
        raise ValueError("Output must not overwrite the source HTML")
    document, count = build_print_html(
        source.read_text(encoding="utf-8"), source.parent.as_uri() + "/", main_only=main_only
    )
    with tempfile.TemporaryDirectory(prefix="beyond-drach-pdf-") as directory:
        temporary = Path(directory)
        printable = temporary / "slides.html"
        printable.write_text(document, encoding="utf-8")
        data = render_pdf(printable, temporary, chrome, timeout)
        if not data.startswith(b"%PDF-"):
            raise ValueError("Chrome did not produce a valid PDF")
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_bytes(data)
    return count


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--html", type=Path, default=DEFAULT_HTML, help="Source deck (default: repository deck)")
    parser.add_argument("--output", type=Path, help="PDF destination (default: ignored artifacts/presentations/)")
    parser.add_argument("--chrome", help="Chrome/Chromium executable, if not found automatically")
    parser.add_argument("--main-only", action="store_true", help="Stop before the Appendix divider")
    parser.add_argument("--timeout", type=float, default=90, help="Browser timeout in seconds (default: 90)")
    args = parser.parse_args()
    if args.timeout <= 0:
        parser.error("--timeout must be positive")
    name = "beyond_drach_main.pdf" if args.main_only else "beyond_drach.pdf"
    output = (args.output or ROOT / "artifacts/presentations" / name).resolve()
    try:
        count = export_pdf(args.html.resolve(), output, find_chrome(args.chrome),
                           main_only=args.main_only, timeout=args.timeout)
    except (OSError, ValueError) as error:
        parser.exit(1, f"PDF export failed: {error}\n")
    print(f"Exported {count} slides: {output}")
    print("Excluded: speaker notes, navigation, slide counters, and browser headers/footers.")


if __name__ == "__main__":
    main()
