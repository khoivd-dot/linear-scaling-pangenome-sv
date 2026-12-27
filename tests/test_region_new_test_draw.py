import json
import os
import subprocess
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import region_new_test_draw as d  # noqa: E402


def test_same_order_whatever_the_input_order_and_only_one_of_the_pair():
    names = [f"r{i}" for i in range(10)] + ["a", "b"]
    got = d.draw({"g": names}, {"g": 4}, {"a", "b"})["g"]
    assert got == d.draw({"g": names[::-1]}, {"g": 4}, {"a", "b"})["g"]
    assert len(got["drawn"]) == 4 and got["pool"] == 12 and len(got["left_out"]) == 1
    assert sorted(got["drawn"] + got["spares"] + got["left_out"]) == sorted(names)


def test_published_list():
    text = subprocess.run([sys.executable, d.__file__], capture_output=True, text=True, check=True).stdout
    with open(os.path.join(ROOT, "docs", "results", "region_new_test_regions.json")) as fh:
        assert fh.read() == text
    out = json.loads(text)
    assert {g: (v["pool"], len(v["drawn"])) for g, v in out["tested"].items()} == {"40 to 60%": (31, 30), "60% or more": (58, 45)}
    chosen = [x for v in out["tested"].values() for x in v["drawn"] + v["spares"]] + out["described_only"]["20 to 40%"]
    assert len(set(chosen)) == len(chosen) and len(d.PAIR & set(chosen)) == 1
    with open(os.path.join(ROOT, "docs", "results", "region_main_regions.json")) as fh:
        assert not set(chosen) & {x for v in json.load(fh)["random"].values() for x in v}
