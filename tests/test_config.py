"""The shipped configuration must parse and match the code's settings."""

import tomllib
from pathlib import Path

from src.experiments import AnnealingSettings
from src.lns import LNSSettings
from src.rules import RuleWeights

ROOT = Path(__file__).parents[1]


def test_config_parses_and_all_sections_are_valid() -> None:
    config = tomllib.loads((ROOT / "config/example_C.toml").read_text(encoding="utf-8"))
    AnnealingSettings(**config["optimization"])
    RuleWeights(**config["weights"])
    lns = dict(config["lns"])
    assert lns.pop("enabled") is False  # LNS stays off in the main pipeline until decided
    LNSSettings(**lns)
    known = {"pair_rule", "spacing_trait", "spacing_fallbacks_cm", "cell_size_m", "shift_radius_cells",
             "group_shift_cells", "exclude_taxa", "weights", "restarts", "hard_spacing_factor", "iterations"}
    for name, variant in config["variants"].items():
        assert set(variant) <= known, f"unknown key in [variants.{name}]: {set(variant) - known}"
        if "weights" in variant:
            RuleWeights(**variant["weights"])
