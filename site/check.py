"""Validate generated pages and their internal links before deployment."""
import json
from html import escape
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "_site"
PREFIX = "/Book-and-Articles/"
HOST = "bookwormseagull1980.github.io"


class PageParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []
        self.ids = set()
        self.main = 0
        self.h1 = 0
        self.schema = False

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "main":
            self.main += 1
        if tag == "h1":
            self.h1 += 1
        if "id" in attrs:
            if attrs["id"] in self.ids:
                raise ValueError("Duplicate element ID: " + attrs["id"])
            self.ids.add(attrs["id"])
        if tag == "script" and attrs.get("type") == "application/ld+json":
            self.schema = True
        for attr in ("href", "src"):
            if attr in attrs:
                self.links.append(attrs[attr])


def check():
    pages = {}
    for path in SITE.rglob("*.html"):
        parser = PageParser()
        text = path.read_text(encoding="utf-8")
        parser.feed(text)
        assert parser.main == 1 and parser.h1 == 1, path
        assert parser.schema and 'rel="canonical"' in text, path
        assert "C:\\Users" not in text and "D:\\论文" not in text, path
        pages[path.relative_to(SITE).as_posix()] = parser
    errors = []
    for route, parser in pages.items():
        for link in parser.links:
            parts = urlsplit(link)
            if parts.netloc and parts.netloc != HOST:
                continue
            if parts.scheme in ("mailto", "javascript", "data"):
                continue
            if parts.path.startswith(PREFIX):
                target = unquote(parts.path[len(PREFIX):]) or "index.html"
            elif not parts.path:
                target = route
            else:
                continue
            if not (SITE / target).is_file():
                errors.append((route, link, "missing target"))
            elif parts.fragment and target in pages and unquote(parts.fragment) not in pages[target].ids:
                errors.append((route, link, "missing anchor"))
    catalogue = json.loads((SITE / "catalogue.json").read_text(encoding="utf-8"))
    research = json.loads((ROOT / "site/research.json").read_text(encoding="utf-8"))
    assert [a["slug"] for a in catalogue] == research["reading_order"]
    dois = [a["doi"] for a in catalogue if a["doi"]]
    assert len(set(dois)) == len(dois)
    expected_pages = len(catalogue) + len(research["topics"]) + 5
    assert len(pages) == expected_pages, (len(pages), expected_pages)
    for article in catalogue:
        if not article["doi"]:
            text = (SITE / ("papers/" + article["slug"] + ".html")).read_text(encoding="utf-8")
            assert 'name="citation_doi"' not in text
            assert "https://doi.org/None" not in text
            assert article["github"] in text
    home = (SITE / "index.html").read_text(encoding="utf-8")
    book = (SITE / "books/beyond-apparent-paths.html").read_text(encoding="utf-8")
    assert home.index('id="book"') < home.index('id="foundations"') < home.index('id="research"')
    assert '"@type": "Book"' in book
    citation = (SITE / "citation.html").read_text(encoding="utf-8")
    for text in (home, book, citation):
        assert 'href="https://doi.org/10.5281/zenodo.25118300"' in text
    for text in (book, citation):
        assert 'href="https://doi.org/10.5281/zenodo.25118301"' in text
    assert '<meta name="citation_doi" content="10.5281/zenodo.25118301">' in book
    assert "The Finger Pointing to the Moon" in book
    assert "Knowing Where to Stop Brings Stability" in book
    assert "five-page public preview" in book
    assert "Beyond%20Apparent%20Paths%20-%20Preview.pdf" in book
    assert "The Starting Point of Logic" in book
    assert "32-chapter contents" in home
    assert "https://creativecommons.org/licenses/by-nc-nd/4.0/" in book
    for text in (home, book):
        assert 'href="https://raw.githubusercontent.com/bookwormseagull1980/Book-and-Articles/main/books/beyond-apparent-paths/Beyond%20Apparent%20Paths%20-%20The%20Practice%20of%20Seeking%20Truth%20from%20Facts.pdf"' in text
    overviews = json.loads((ROOT / "site/web-overviews.json").read_text(encoding="utf-8"))["papers"]
    assert set(overviews) == set(research["reading_order"])
    for article in catalogue:
        assert article["web_summary"] == overviews[article["slug"]]["summary"]
        page_text = (SITE / ("papers/" + article["slug"] + ".html")).read_text(encoding="utf-8")
        assert escape(article["web_summary"]) in page_text
        assert escape(article["abstract"]) in home
    assert "Choose a question" in home
    assert home.count('<summary>Manuscript abstract</summary>') == len(catalogue)
    if errors:
        raise AssertionError(errors)
    print(f"Validated {len(pages)} pages, {len(catalogue)} articles, internal links and {len(dois)} distinct DOI records.")


if __name__ == "__main__":
    check()
