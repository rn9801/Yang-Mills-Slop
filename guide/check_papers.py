"""Check that the two 3D papers are complete and all companion links resolve."""
from pathlib import Path
import re
from urllib.parse import unquote

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
SRC = ROOT / "3d"
CORE = "three-dimensional-higgs.pdf"
PROGRESS = "higher-rank-mass-gap.pdf"
GITHUB = "https://github.com/rn9801/Yang-Mills-Workspace/blob/main/"
GITHUB_DIR = "https://github.com/rn9801/Yang-Mills-Workspace/tree/main/"


def sources(name):
    seen = set()
    todo = [name]
    while todo:
        n = todo.pop()
        if n in seen:
            continue
        seen.add(n)
        txt = (SRC / f"{n}.tex").read_text(encoding="utf-8")
        todo += re.findall(r"\\(?:input|readchapter)\{([a-zA-Z0-9_-]+)\}", txt)
    return seen


def check_split():
    core, progress = sources("main"), sources("progress")
    unused = {p.stem for p in SRC.glob("*.tex")} - core - progress
    assert not unused, sorted(unused)
    assert core & progress == {"preamble", "references"}, sorted(core & progress)
    print(f"PASS  {len(core | progress)} TeX files in the 3D papers, sharing preamble and references")


def check_pdfs():
    anchors = {}
    for pdf in (CORE, PROGRESS, "planar-higgs.pdf", "planar-large-n.pdf", "proof-guide.pdf"):
        with pymupdf.open(DOCS / pdf) as doc:
            anchors[pdf] = doc.resolve_names()
            local, external, github = 0, 0, 0
            for page in doc:
                for link in page.get_links():
                    if link.get("uri", "").startswith(GITHUB):
                        file = unquote(link["uri"][len(GITHUB):].split("#")[0])
                        assert (ROOT / file).is_file(), (pdf, page.number + 1, file)
                        github += 1
                    elif link.get("uri", "").startswith(GITHUB_DIR):
                        directory = unquote(link["uri"][len(GITHUB_DIR):].split("#")[0])
                        assert (ROOT / directory).is_dir(), (pdf, page.number + 1, directory)
                        github += 1
                    elif link.get("file"):
                        # Depending on the PyMuPDF version a GoToR action can
                        # be reported as a named destination or a file launch.
                        obj = doc.xref_object(link["xref"])
                        target = re.search(r"/F\s*\(([^)]+)\)", obj)
                        dest = re.search(r"/D\s*\(([^)]+)\)", obj)
                        assert target and dest and "/GoToR" in obj, obj
                        assert pdf == PROGRESS and target[1] == CORE, (pdf, obj)
                        assert dest[1] in anchors[CORE], (page.number + 1, dest[1])
                        external += 1
                    elif "page" in link and "uri" not in link:
                        assert 0 <= link["page"] < len(doc), (pdf, page.number + 1, link)
                        local += 1
            if pdf == PROGRESS:
                assert external, "No links from Paper II to Paper I"
            if pdf in ("proof-guide.pdf", "planar-large-n.pdf"):
                assert github, f"No source links in {pdf}"
            print(f"PASS  {pdf} ({len(doc)} pages), {local} internal, "
                  f"{external} companion, {github} repository links")


if __name__ == "__main__":
    check_split()
    check_pdfs()
