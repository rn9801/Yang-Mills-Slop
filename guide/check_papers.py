"""Offline consistency checks on the complete collection after a LaTeX build.

Read the TeX recorder files and final auxiliary files. This checks what was
actually typeset, including the two branches of the shared 3D bibliography.
It does not require Git, access to publishers, or an internet connection.
"""
from collections import Counter
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
BUILD = ROOT / ".build"
GITHUB = "https://github.com/rn9801/Yang-Mills-Workspace/"
CORE = "three-dimensional-higgs"
PROGRESS = "higher-rank-mass-gap"
GUIDE = "proof-guide"
PURE = ("determinant-Wilson", "unitary-gaplessness",
        "SU-N-weak-coupling-note", "SU-N-phase-transitions")
# Public PDF stem -> job directory and job name relative to .build/.
JOBS = {
    "planar-higgs": "planar/main",
    "planar-large-n": "large-n/main",
    "weak-higgs": "weak/weak-higgs",
    CORE: "three/main",
    PROGRESS: "three/progress",
    **{name: f"{name}/{name}" for name in PURE},
    GUIDE: "guide/main",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def tex_inputs(job):
    """All project TeX files actually read by this job."""
    records = job.with_suffix(".fls").read_text(encoding="utf-8").splitlines()
    cwd = Path(next(s[4:] for s in records if s.startswith("PWD ")))
    inputs = set()
    for line in records:
        if line.startswith("INPUT ") and line.endswith(".tex"):
            file = (cwd / line[6:]).resolve()
            if ROOT in file.parents and BUILD not in file.parents:
                inputs.add(file.relative_to(ROOT).as_posix())
    require(inputs, f"No project inputs recorded for {job}")
    return inputs


def check_jobs():
    inputs = {}
    references = {}
    public = {path.stem for path in DOCS.glob("*.pdf")}
    require(public == set(JOBS), f"Missing or extra PDFs: {public ^ set(JOBS)}")
    for name, path in JOBS.items():
        job = BUILD / path
        inputs[name] = tex_inputs(job)
        require(job.with_suffix(".pdf").read_bytes() == (DOCS / f"{name}.pdf").read_bytes(),
                f"Published copy differs from {job}.pdf")
        log = job.with_suffix(".log").read_text(encoding="utf-8", errors="replace")
        issues = re.findall(r"^.*(?:Warning:|pdfTeX warning|Overfull \\[hv]box|"
                            r"Missing character:|multiply defined|^! ).*$", log, re.M)
        require(not issues, f"TeX issues for {name}: {issues[:8]}")
        aux = job.with_suffix(".aux").read_text(encoding="utf-8")
        entries = re.findall(r"^\\bibcite\{([^}]+)\}", aux, re.M)
        cited = {key.strip() for group in re.findall(r"^\\citation\{([^}]+)\}", aux, re.M)
                 for key in group.split(",")}
        refs = set(entries)
        if name != GUIDE:
            require(refs, f"Missing bibliography for {name}")
        require(len(entries) == len(refs), f"Duplicate bibliography key in {name}")
        require(refs == cited, f"{name}: undefined {cited - refs}, unused {refs - cited}")
        references[name] = refs
    available = {p.relative_to(ROOT).as_posix() for sub in ("2d", "3d", "pure-gauge", "guide")
                 for p in (ROOT / sub).rglob("*.tex")}
    used = set.union(*inputs.values())
    require(used == available, f"Unaccounted TeX inputs: {used ^ available}")
    shared = inputs[CORE] & inputs[PROGRESS]
    require(shared == {"3d/preamble.tex", "3d/references.tex"}, f"3D split: {shared}")
    owners = {name for name, files in inputs.items()
              if "pure-gauge/unitary-trace-lemma.tex" in files}
    require(owners == {"determinant-Wilson"}, f"Unexpected short-loop location: {owners}")
    print(f"PASS  {len(used)} TeX sources, {len(JOBS) - 1} manuscripts and one guide"
          f", {sum(map(len, references.values()))} cited bibliography entries across papers")
    return references


def check_url(uri, where):
    """Check repository destinations locally. Other URLs get a syntax check."""
    parts = urlsplit(uri)
    require(parts.scheme in {"https", "http"} and parts.netloc and not re.search(r"\s", uri),
            f"Malformed link at {where}: {uri}")
    for kind in ("blob", "tree"):
        prefix = f"{GITHUB}{kind}/main/"
        if uri.startswith(prefix):
            path = (ROOT / unquote(urlsplit(uri[len(prefix):]).path)).resolve()
            valid = path.is_file() if kind == "blob" else path.is_dir()
            require(valid and ROOT in path.parents, f"Bad repository link at {where}: {uri}")
            return True
    return False


def check_pdfs(references):
    totals = Counter()
    core_anchors = set()
    for name in JOBS:
        with pymupdf.open(DOCS / f"{name}.pdf") as doc:
            require(doc.metadata["title"], f"Missing title: {name}")
            toc = doc.get_toc()
            require(toc and all(1 <= entry[2] <= len(doc) for entry in toc),
                    f"Missing or unresolved bookmark: {name}")
            anchors = doc.resolve_names()
            if name == CORE:
                core_anchors = set(anchors)
            if name == "determinant-Wilson":
                require(any(title.startswith("C A trace identity") for _, title, _ in toc),
                        "Missing Appendix C bookmark")
            links = Counter()
            cited_destinations = set()
            for page in doc:
                where = f"{name}, page {page.number + 1}"
                for link in page.get_links():
                    if link.get("uri"):
                        github = check_url(link["uri"], where)
                        links["repository" if github else "web"] += 1
                    elif link.get("file"):
                        # A GoToR can be reported as a file launch. Check the
                        # underlying target and its named destination in Paper I.
                        obj = doc.xref_object(link["xref"])
                        target = re.search(r"/F\s*\(([^)]+)\)", obj)
                        dest = re.search(r"/D\s*\(([^)]+)\)", obj)
                        require(target and dest and "/GoToR" in obj and name == PROGRESS
                                and target[1] == CORE + ".pdf" and dest[1] in core_anchors,
                                f"Bad companion link at {where}: {obj}")
                        links["companion"] += 1
                    else:
                        require(0 <= link.get("page", -1) < len(doc),
                                f"Bad internal link at {where}: {link}")
                        links["internal"] += 1
                        cited_destinations.add(link.get("nameddest") or "")
            if name == PROGRESS:
                require(links["companion"], "No links from Paper II to Paper I")
            if name in {GUIDE, "planar-large-n"}:
                require(links["repository"], f"Missing source links in {name}")
            require(links["internal"], f"No internal links in {name}")
            missing = {key for key in references[name] if "cite." + key not in anchors}
            require(not missing, f"{name}: missing bibliography destinations {missing}")
            # A bibliography destination can exist even for an uncited item.
            # The in-text links below also exclude a silent nocite shortcut.
            if any(key.startswith("cite.") for key in cited_destinations):
                unlinked = {key for key in references[name] if "cite." + key not in cited_destinations}
                require(not unlinked, f"{name}: unlinked citations {unlinked}")
            totals.update(links)
            totals["pages"] += len(doc)
            print(f"PASS  {name}.pdf ({len(doc)} pages, {len(references[name])} references)"
                  f", {links['internal']} internal, {links['companion']} companion,"
                  f" {links['repository']} repository links")
    print(f"PASS  {totals['pages']} pages including guide, "
          f"{totals['web']} other web links checked for syntax only")


def check_markdown():
    count = 0
    linked = set()
    files = list(ROOT.glob("*.md"))
    for folder in ("2d", "3d", "pure-gauge", "guide", "docs"):
        files.extend((ROOT / folder).rglob("*.md"))
    for path in sorted(files):
        body = path.read_text(encoding="utf-8")
        body = re.sub(r"^~~~.*?^~~~\s*$|^```.*?^```\s*$", "", body, flags=re.M | re.S)
        # Journal identifiers can contain parentheses, e.g. an Elsevier DOI.
        for link in re.findall(r"\]\(((?:[^()\s]|\([^()\s]*\))+)\)", body):
            url = urlsplit(link)
            if url.scheme:
                check_url(link, path)
                continue
            target = (path.parent / unquote(url.path)).resolve() if url.path else path
            require(ROOT in target.parents and target.exists(), f"{path}: missing {link}")
            if path == ROOT / "README.md" and target.suffix == ".pdf":
                linked.add(target.stem)
            if url.fragment and target.suffix == ".md":
                headings = re.findall(r"^#{1,6}\s+(.+)$", target.read_text(encoding="utf-8"), re.M)
                slugs = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
                require(unquote(url.fragment) in slugs, f"{path}: missing heading {link}")
            count += 1
    require(linked == set(JOBS), f"PDFs missing from the collection index: {set(JOBS) - linked}")
    print(f"PASS  {count} local Markdown links including section anchors")


if __name__ == "__main__":
    check_pdfs(check_jobs())
    check_markdown()
