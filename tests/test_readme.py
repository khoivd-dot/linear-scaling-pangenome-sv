"""README.md must match the committed results and link to files that exist."""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def test_results_table_is_current():
    run = subprocess.run([sys.executable, str(ROOT / "scripts" / "readme_glance.py"), "--check"],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr


def test_local_links_exist():
    text = (ROOT / "README.md").read_text()
    links = set(re.findall(r"\]\(([^)#\s]+)", text) + re.findall(r'src="([^"]+)"', text))
    missing = [x for x in links if not x.startswith("http") and not (ROOT / x).exists()]
    assert not missing
