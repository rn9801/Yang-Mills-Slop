"""Export Paper I label numbers, page numbers and PDF anchors for Paper II."""
from pathlib import Path
import re
import sys


def export_labels(directory: Path) -> None:
    exported = []
    keys = set()
    for line in (directory / "main.aux").read_text(encoding="utf-8").splitlines():
        if not line.startswith(r"\newlabel{"):
            continue
        match = re.match(r"\\newlabel\{([^}]+)\}\{\{([0-9.]+)\}", line)
        if not match or match[1] in keys:
            raise ValueError(f"Unexpected or duplicate label in Paper I: {line}")
        keys.add(match[1])
        # xr-hyper adds the companion PDF path to the external link target.
        pos = match.start(2)
        exported.append(line[:pos] + "I." + line[pos:])
    if not exported:
        raise ValueError("No labels found. Build Paper I first.")
    target = directory / "part-one.aux"
    text = "\n".join(exported) + "\n"
    if not target.exists() or target.read_text(encoding="utf-8") != text:
        target.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    export_labels(Path(sys.argv[1]))
