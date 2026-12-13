"""List every number in the manuscript source that does not appear among the ledger values.

Run from the repo root after the three ledger scripts. Reads their printed tables (python3
docs/paper/ledger/<part>.py) and docs/paper/manuscript.src.md. Unmatched numbers are either
parameters/identifiers (fine) or results that need a ledger row (not fine): read the list.
"""
import re, subprocess, sys

NUM = re.compile(r"(?<![\w.#-])[-+]?\d[\d,]*(?:\.\d+)?")

def norm(tok):
    t = tok.replace(",", "").lstrip("+")
    try:
        v = float(t)
    except ValueError:
        return set()
    out = {t, t.lstrip("-")}
    if "." in t:
        out.add(t.rstrip("0").rstrip("."))
    return out

ledger = set()
for part in ("chunking", "calling", "frontier"):
    txt = subprocess.run([sys.executable, f"docs/paper/ledger/{part}.py"], capture_output=True, text=True).stdout
    for line in txt.splitlines():
        cells = line.split("|")
        if len(cells) > 3 and cells[1].strip().startswith("N-"):
            for tok in NUM.findall(cells[2]):
                ledger |= norm(tok)

src = open("docs/paper/manuscript.src.md").read()
body = src.split("## Methods")[0]  # results-bearing text; Methods is parameters
body = re.sub(r"`[^`]*`", " ", body)          # code spans
body = re.sub(r"\[@[^\]]*\]", " ", body)       # citations
missing = {}
for tok in NUM.findall(body):
    keys = norm(tok)
    if keys and not (keys & ledger):
        missing.setdefault(tok, 0)
        missing[tok] += 1
for tok, n in sorted(missing.items(), key=lambda kv: kv[0]):
    print(f"{tok}\t{n}")
