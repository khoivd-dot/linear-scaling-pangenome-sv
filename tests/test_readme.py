"""README.md and its detail pages must match the committed results, and their local links must work."""
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PAGES = ["README.md"] + [f"docs/{p}.md" for p in ("RESULTS", "HOW_IT_WORKS", "REPRODUCE", "REPOSITORY", "CHANGES")]


def test_results_tables_are_current():
    run = subprocess.run([sys.executable, str(ROOT / "scripts" / "readme_glance.py"), "--check"],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr


def anchors(path):
    """The names that a link to this page can end with: headings as GitHub writes them, and explicit ids."""
    text = re.sub(r"^```.*?^```", "", path.read_text(), flags=re.S | re.M)
    names = set(re.findall(r'<a id="([^"]+)"', text))
    for title in re.findall(r"^#+ (.+)$", text, flags=re.M):
        title = re.sub(r"\]\([^)]*\)", "", title.strip().lower())
        names.add(re.sub(r"[^\w\- ]", "", title).replace(" ", "-"))
    return names


@pytest.mark.parametrize("page", PAGES)
def test_local_links_work(page):
    path = ROOT / page
    text = path.read_text()
    links = set(re.findall(r"\]\(([^)\s]+)", text) + re.findall(r'src="([^"]+)"', text))
    broken = []
    for link in links:
        if link.startswith("http"):
            continue
        name, _, anchor = link.partition("#")
        target = path.parent / name if name else path
        if not target.exists() or (anchor and target.suffix == ".md" and anchor not in anchors(target)):
            broken.append(link)
    assert not broken
