import json
import mrich
from pathlib import Path

CONFIG = None
DEFAULT_CONFIG_PATH = (Path(__file__).parent.parent / "config.json").resolve()

VARIABLES = {
    "GRAPH_LOCATION": str,
    "GRAPH_USERNAME": str,
    "GRAPH_PASSWORD": str,
    "GRAPH_MAX_CONNECTION_POOL": int,
    "FRAGMENT_OVERLAP_CUTOFF": float,
    "FRAGMENT_DISTANCE_CUTOFF": float,
    "FRAGMENT_TERMINAL_SYNTHONS": bool,
    "FRAGMENT_NHOPS_SYNTHONS": int,
    "FRAGMENT_TERMINAL_SUBNODES": bool,
    "FRAGMENT_NHOPS_SUBNODES": int,
    "FRAGMENT_CHECK_SINGLE_MOL": bool,
    "FRAGMENT_CHECK_CARBONS": bool,
    "FRAGMENT_CHECK_CARBON_RING": bool,
    "KNITWORK_NUM_CONNECTIONS": int,
    "KNITWORK_MAX_HOPS": int,
    "KNITWORK_MIN_RESULTS": int,
    "KNITWORK_QUERY_TIMEOUT": float,
    "KNITWORK_NLIMIT": int | None,
    "KNITWORK_PREVENT_CYCLES": bool,
    "KNITWORK_SIMILARITY_THRESHOLD": float,
    "KNITWORK_SIMILARITY_METRIC": str,
    "FINGERPRINT_FDEF": str,
    "FINGERPRINT_MAXPOINTCOUNT": int,
    "FINGERPRINT_BINS": str,
}

DEFAULTS = {
    "FRAGMENT_TERMINAL_SYNTHONS": True,
    "FRAGMENT_NHOPS_SYNTHONS": 5,
    "FRAGMENT_TERMINAL_SUBNODES": False,
    "FRAGMENT_NHOPS_SUBNODES": 1,
    "FRAGMENT_OVERLAP_CUTOFF": 0.56,
    "FRAGMENT_DISTANCE_CUTOFF": 5.0,
    "FRAGMENT_CHECK_SINGLE_MOL": True,
    "FRAGMENT_CHECK_CARBONS": True,
    "FRAGMENT_CHECK_CARBON_RING": False,
    "FRAGMENT_MIN_CARBONS": 3,
    "SUBNODES_FROM_SYNTHONS": False,
    "KNITWORK_NUM_CONNECTIONS": 4,
    "KNITWORK_MAX_HOPS": 3,
    "KNITWORK_MIN_RESULTS": 5,
    "KNITWORK_QUERY_TIMEOUT": 30.0,
    "KNITWORK_NLIMIT": None,
    "KNITWORK_PREVENT_CYCLES": True,
    "KNITWORK_SIMILARITY_THRESHOLD": 0.9,
    "KNITWORK_SIMILARITY_METRIC": "usersimilarity.tanimoto_similarity",
    "FINGERPRINT_FDEF": "FeatureswAliphaticXenon.fdef",
    "FINGERPRINT_MAXPOINTCOUNT": 2,
    "FINGERPRINT_BINS": "[[0, 2], [2, 5], [5, 8]]",
    "GRAPH_MAX_CONNECTION_POOL": 20,
}


def load_config(
    config_path: str | Path | None = None,
) -> dict:
    """Load configuration from JSON, or use defaults"""

    config_path = Path(config_path or DEFAULT_CONFIG_PATH)

    if config_path.exists():
        return json.load(open(config_path, "rt"))
    else:
        config = DEFAULTS.copy()
        dump_config(config, config_path=config_path)
        return config


def dump_config(
    config: dict,
    config_path: str | Path | None = None,
) -> None:
    """Dump configuration as JSON"""

    config_path = Path(config_path or DEFAULT_CONFIG_PATH)
    mrich.writing(config_path)
    json.dump(config, open(config_path, "wt"), indent=2)


def setup_config(
    config_path: str | Path | None = None,
) -> None:
    """Set global CONFIG variable"""

    global CONFIG
    CONFIG = load_config(config_path=config_path)


def print_config(prefix: str = None) -> None:
    """Print configuration"""

    if prefix:
        mrich.var(
            f"CONFIG ({prefix})",
            {k: v for k, v in CONFIG.items() if k.startswith(prefix)},
        )
    else:
        mrich.var("CONFIG", CONFIG)
