"""Gene benchmark cost ceiling: the estimate scales as described and an overrun is refused."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import budget  # noqa: E402

U = {"graph_build": 8.0, "panel_index": 1.0, "reads_per_donor": 10.0, "genotype_per_donor": 0.5}


def test_reads_are_shared_between_loci():
    e = budget.estimate(2, 2, 1, 0.1, fixed_usd=5, retry_factor=1, units=U)
    assert e["vcpu_hours_by_part"] == {"graph_build": 16.0, "panel_index": 2.0, "reads": 20.0, "genotype": 2.0}
    assert e["vcpu_hours"] == 40.0 and e["usd"] == pytest.approx(9.0)
    assert budget.estimate(2, 2, 1, 0.1, retry_factor=2, units=U)["vcpu_hours"] == 80.0


def test_ceiling_keeps_a_reserve_and_counts_spending():
    assert budget.fits(40, 50) and not budget.fits(40.01, 50)
    assert not budget.fits(30, 50, spent_usd=15)


def test_unit_costs_come_from_the_committed_runs():
    u = budget.unit_costs()
    assert set(u) == set(U) and all(x > 0 for x in u.values())
