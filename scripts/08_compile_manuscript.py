#!/usr/bin/env python3
"""Compile manuscript: sequential Vancouver numbering, citation audit, deliverable Markdown."""
from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
OUT = BASE / "out"
DATA = BASE / "data"


def main():
    text = (BASE / "manuscript_draft.md").read_text(encoding="utf-8")
    meta = json.loads((DATA / "references.json").read_text(encoding="utf-8"))
    body = text.replace("{{REFERENCES}}", "")
    cite_blocks = re.findall(r"\[[^\]]*@[^\]]*\]", body)
    keys = re.findall(r"@([A-Za-z0-9_]+)", " ".join(cite_blocks))
    c = Counter(keys)
    order = list(dict.fromkeys(keys))
    missing, unused = sorted(set(c) - set(meta)), sorted(set(meta) - set(c))
    print("citations", sum(c.values()), "unique", len(order), "MISSING", missing, "UNUSED", unused)
    if missing or unused:
        raise SystemExit("Abort: citation mismatch")
    num = {k: i + 1 for i, k in enumerate(order)}

    def repl(m):
        return "[" + ", ".join(str(num[k]) for k in re.findall(r"@([A-Za-z0-9_]+)", m.group(1))) + "]"

    numbered = re.sub(r"\[((?:@[A-Za-z0-9_]+(?:\s*;\s*|\s*,\s*)*)+)\]", repl, text)
    # The "## References" heading is already present in manuscript_draft.md;
    # emit only the numbered entries to avoid a duplicated heading (clause 27).
    refs = [
        f"{num[k]}. {re.sub(r'\.{2,}', '.', meta[k]['vancouver']).strip()}" for k in order
    ]
    final = numbered.replace("{{REFERENCES}}", "\n".join(refs))
    (BASE / "manuscript_numbered.md").write_text(final, encoding="utf-8")
    (OUT / "references_ordered.md").write_text("\n".join(refs) + "\n", encoding="utf-8")
    print("WROTE manuscript_numbered.md with", len(order), "numbered references")


if __name__ == "__main__":
    main()
