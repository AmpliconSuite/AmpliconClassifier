#!/usr/bin/env python3

import json
import logging
import os

try:
    from pathlib import Path

    HAS_PATHLIB = True
except ImportError:
    HAS_PATHLIB = False

# Default configuration values
DEFAULT_CONFIG = {
    "tot_min_del": 5000,      # non-trivial deletion size
    "minCycleSize": 5000,     # minimum size of AA cycle to consider as valid
    "compCycContCut": 500000,  # minimum total complex cycle size for classifying complex cycles
    "compCycHighCN": 2.5,     # CN at which complex circular cycles count toward compCycHighCNContCut (0 = off)
    "compCycHighCNContCut": 50000,  # minimum total size of those cycles for classifying complex cycles
    "anyCycContcut": 10000,   # minimum total complex path/cycle size for complex amplicon
    "ampLenOverMinCN": 5000,  # amount of amplicon over minimum CN to trigger focal amp call
    "cycCut": 0.12,           # minimum proportion cycle weight in cyclic path for ecDNA
    "compCut": 0.3,           # minimum proportion cycle weight in complex cyclic path for complex ecDNA
    "rearr_cnc_min_edges": 5,     # rearrangement edges that make an otherwise Linear amplicon Complex-non-cyclic
    "rearr_cnc_require_invalid_mass": True,  # apply that rule only to profiles with No amp/Invalid mass
    "rearr_cnc_min_amp_len": 0,   # minimum bp amplified over min_amp_cn for that rule
    "nofscna_count_cnc": True,    # count Complex-non-cyclic with Linear mass against No amp/Invalid mass
    "min_amp_cn": 4.5,        # minimum CN for focal amp
    "sig_amp": 7,             # minimum CN for significantly amplified focal amp
    "high_amp": 12,           # minimum CN for high CN focal amp
    "max_segdup_size": 1000000,  # maximum allowed size for something to be a segmental dup
    "segdup_max_extra_fraction": 0.25,  # maximum additional CN ratio beyond baseline 2x for a segmental dup
    "decomposition_strictness": 0.1,    # for singleton paths/cycles, strictness scale of filtering path flow against CN
    "lc_cycle_max_bp_fraction": 0.10,  # max LC-overlapping bp fraction allowed per path/cycle
    "lc_cycle_max_breakend_fraction": 0.10,  # max LC-overlapping discordant breakend fraction allowed per path/cycle
    "min_flow": 1.0,          # minimum flow to consider path for classification as valid focal amp

    # bfb-related items
    "min_fb_read_prop": 0.25,          # min proportion of SV reads in foldbacks to call BFB
    "fb_break_weight_prop": 0.25,      # min proportion of utilized path/cycle SVs supporting BFB foldbacks (weighted by flow)
    "bfb_linear_walk_weight": 1.0,     # weight of long SV-free open paths in the denominator of that proportion
    "min_fb_break_weight": 1.5,        # native BFB: min foldback steps in paths/cycles, weighted by path/cycle CN
    "min_bfb_walks": 2,                # native BFB: min paths/cycles with a foldback (and no interchromosomal step)
    "min_bfb_foldbacks": 2,            # native BFB: min foldback steps in those paths/cycles
    "bfb_allow_interchrom_walks": False,  # native BFB: without such paths/cycles, use those with an interchromosomal step
    "bfb_skip_simple_inversions": True,   # native BFB: do not count the two junctions of a simple inversion as foldbacks
    "fb_dist_cut": 50000,              # max distance between ends for inversion to be foldback (BFBArchitect is fixed at 50000; keep matched)
    "max_foldback_edges_qc": 100,      # max foldback edge count before treating the amplicon as a QC artifact
    "fb_artifact_min_amp_len": 50000,  # bp over min_amp_cn needed to keep a Linear/CNC call when foldbacks are judged artifactual
    "max_nonbfb_break_weight": 0.5,    # max proportion of utilized path/cycle SVs supporting non-foldback connections
    "min_bfb_cycle_weight_ratio": 0.6,  # minimum flow*length weighted proportion of BFB-like paths/cycles for BFB
    "min_bfb_feature_size": 5000,      # minimum BFB feature size (bp) after CN trimming; smaller features are dropped
    "bfbarchitect_max_score": 2.8,     # maximum BFBArchitect score considered passing
    "bfbarchitect_cycle_overlap_threshold": 0.95,  # min cycle overlap with BFBArchitect intervals to mark BFB
    "bfbarchitect_min_lp_bound": 25,  # no BFBArchitect reconstruction when the best possible fit per copy exceeds this value
    "bfbarchitect_max_time": 7200,  # seconds allowed per BFBArchitect reconstruction (0 = no limit); timed-out results may not repeat
    "bfbarchitect_deletion": True,  # BFBArchitect deletion correction (its default before 1.0.3)
    "bfbarchitect_max_region_segments": 50,              # max segments in a BFB candidate region before skipping it
    "bfbarchitect_whole_graph_max_sequence_edges": 150,  # skip whole-graph fallback above this graph size if foldback signal is weak
    "bfbarchitect_whole_graph_max_discordant_edges": 50,  # skip whole-graph fallback above this SV count if foldback signal is weak
    "bfbarchitect_whole_graph_min_foldback_fraction": 0.1,  # min foldback/discordant edge fraction for complex whole-graph retry
    "bfbarchitect_whole_graph_max_large_chrom_count": 3,  # skip whole-graph fallback when this many chromosomes have large spans
    "bfbarchitect_whole_graph_min_large_chrom_bp": 250000,  # min chromosome contribution counted by the multichromosomal skip

    # FAN (Focal amplification in neochromosome) related items
    "fan_ecDNA_min_cn": 60,  # minimum graph CN required for all segments in an ecDNA cycle when FAN is detected

    # TID-related items
    "tid_cn_ratio_max": 2.5,             # maximum inner/background CN ratio for TID (C3)
    "tid_cn_ratio_max_tight_fb": 4.0,    # relaxed C3 cap when the shorter foldback is < tid_tight_fb_size
    "tid_tight_fb_size": 50000,          # foldback span (bp) below which the relaxed ratio cap applies
    "tid_max_foldback_span": 1000000,    # maximum allowed span (bp) for either selected foldback (C1b)
    "tid_close_endpoint_dist": 25000,    # C1b carve-out: waive span limit if foldback endpoints are within this distance
    "tid_max_inner_cn": 12,             # maximum CN of any inner segment for TID (C3c); reuses high_amp scale

    # known false amplicon filter
    "known_false_min_score": 0.855,           # min similarity score to a stored event row when either side has an SV
    "known_false_min_jaccard": 0.90,          # min segment Jaccard index to a stored event row for a feature with no SV > 1 kb
    "known_false_max_ignored_sv_size": 1000,  # feature SVs up to this span (bp) do not count as SVs for the Jaccard test
    "known_false_min_copy_share": 0.65,       # footprint test: min share of the feature's copies above CN 4.5 inside the event footprint
    "known_false_private_sv_max_cn": 4.5,     # footprint test: SVs > 1 kb outside the event's junction set must have CN below this

    # Values used instead of the above for amplicons whose cycles file has the '#CycleExtractor' header.
    # CycleExtractor walks end at copy-number steps and often hold several foldbacks, so AA-tuned rules undercount
    # rearranged and BFB structure. Keys given in a custom config replace these defaults one by one.
    "cycleextractor_overrides": {
        "rearr_cnc_require_invalid_mass": False,
        "rearr_cnc_min_amp_len": 5000,
        "min_bfb_walks": 1,
        "bfb_linear_walk_weight": 0.0,
        "bfb_allow_interchrom_walks": True,
        "bfb_skip_simple_inversions": True,
        "compCycContCut": 500000,
        "compCycHighCN": 0,
        "fb_break_weight_prop": 0.3,
        "nofscna_count_cnc": False
    }
}

BOOLEAN_PARAMS = {"nofscna_count_cnc", "rearr_cnc_require_invalid_mass", "bfb_allow_interchrom_walks", "bfb_skip_simple_inversions",
                  "bfbarchitect_deletion"}
OVERRIDE_PARAMS = ("cycleextractor_overrides",)


def get_default_config_path():
    """Get the path to the default config file in the ampclasslib directory."""
    # Get the directory containing this file
    if HAS_PATHLIB:
        ampclasslib_dir = Path(__file__).parent
        return str(ampclasslib_dir / "default_config.json")
    else:
        # Fallback for older Python versions
        ampclasslib_dir = os.path.dirname(os.path.abspath(__file__))
        return os.path.join(ampclasslib_dir, "default_config.json")


def _same_value(a, b):
    # True == 1 in Python, but a boolean parameter set to 1 (or a number set to true) is still a change
    return a == b and isinstance(a, bool) == isinstance(b, bool)


def config_differences(config, reference=None):
    """
    List the parameters in config whose values differ from reference (DEFAULT_CONFIG by default).

    Keys of an override block are compared one by one and named "block.key". Keys that are missing from
    config, or unknown to reference, are skipped.

    Returns:
        list of (name, value, reference_value) tuples, in reference order
    """
    if reference is None:
        reference = DEFAULT_CONFIG
    differences = []
    for key, ref_value in reference.items():
        if key not in config:
            continue
        value = config[key]
        if isinstance(ref_value, dict) and isinstance(value, dict):
            for sub_key, sub_ref in ref_value.items():
                if sub_key in value and not _same_value(value[sub_key], sub_ref):
                    differences.append(("{}.{}".format(key, sub_key), value[sub_key], sub_ref))
        elif not _same_value(value, ref_value):
            differences.append((key, value, ref_value))
    return differences


def _format_value(value):
    return json.dumps(value) if isinstance(value, (bool, dict, list, str)) or value is None else str(value)


def create_default_config_file():
    """
    Create the default config file if it doesn't exist or if it differs from DEFAULT_CONFIG.

    AC always runs with DEFAULT_CONFIG unless --config is given, so edits to this file are discarded.
    When the file held values other than the defaults, say so loudly and list them.
    """
    config_path = get_default_config_path()

    # Always write if file doesn't exist
    should_write = not os.path.exists(config_path)
    discarded = []
    unreadable = False

    # If file exists, check if it matches DEFAULT_CONFIG
    if not should_write:
        try:
            with open(config_path, 'r') as f:
                existing_config = json.load(f)

            # Compare existing config with DEFAULT_CONFIG
            # Check if any values differ or if keys are missing/extra
            if (existing_config != DEFAULT_CONFIG or
                    set(existing_config.keys()) != set(DEFAULT_CONFIG.keys())):
                should_write = True
                if isinstance(existing_config, dict):
                    discarded = config_differences(existing_config)
                else:
                    unreadable = True

        except (json.JSONDecodeError, IOError):
            # If we can't read/parse the file, rewrite it
            should_write = True
            unreadable = True

    # Write the default config if needed
    if should_write:
        with open(config_path, 'w') as f:
            json.dump(DEFAULT_CONFIG, f, indent=4)

        if discarded:
            lines = ["{} differed from AmpliconClassifier's defaults and was restored. "
                     "These values in it were NOT used:".format(config_path)]
            lines.extend("  {} = {} (running with {})".format(name, _format_value(value), _format_value(default))
                         for name, value, default in discarded)
            lines.append("To run with custom parameters, put them in a separate file and pass --config <file>. "
                         "(Defaults left over from an older AmpliconClassifier version are listed here too.)")
            logging.warning("\n".join(lines))
        elif unreadable:
            logging.warning("{} could not be read as a JSON object and was restored to AmpliconClassifier's "
                            "defaults. To run with custom parameters, pass --config <file>.".format(config_path))
        else:
            logging.info("Updated default config file")

    return config_path


def nondefault_parameter_lines(effective_config):
    """
    Describe the parameters in effect that differ from DEFAULT_CONFIG, one log line each.

    Args:
        effective_config (dict): parameter values in use, after config files and command-line flags

    Returns:
        list of str: "Non-default parameters in effect:" and one indented line per parameter, or a single
        line saying that every parameter has its default value
    """
    differences = config_differences(effective_config)
    if not differences:
        return ["All configuration parameters have their default values"]
    lines = ["Non-default parameters in effect:"]
    lines.extend("  {} = {} (default {})".format(name, _format_value(value), _format_value(default))
                 for name, value, default in differences)
    return lines


def _validate_value(param, value, name):
    if param in BOOLEAN_PARAMS:
        if not isinstance(value, bool):
            raise ValueError("{} must be true or false".format(name))
    elif isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("{} must be a number".format(name))
    elif value < 0:
        raise ValueError("{} must be non-negative".format(name))


def validate_config(config):
    """
    Ensure config has all required keys and validate values.

    Args:
        config (dict): Configuration parameters - will be modified in place

    Raises:
        ValueError: If any value is invalid
    """
    # Ensure all required keys exist, fill with defaults if missing
    for key, default_value in DEFAULT_CONFIG.items():
        if key not in config:
            config[key] = dict(default_value) if isinstance(default_value, dict) else default_value

    # Override blocks: keys given replace the defaults one by one
    for block in OVERRIDE_PARAMS:
        if not isinstance(config[block], dict):
            raise ValueError("{} must be an object of parameter values".format(block))
        merged = dict(DEFAULT_CONFIG[block])
        merged.update(config[block])
        for key, value in merged.items():
            if key not in DEFAULT_CONFIG or key in OVERRIDE_PARAMS:
                raise ValueError("{} has unknown parameter {}".format(block, key))
            _validate_value(key, value, block + "." + key)
        config[block] = merged

    for param in DEFAULT_CONFIG:
        if param not in OVERRIDE_PARAMS:
            _validate_value(param, config[param], param)

    # Validate percentage/ratio values
    if not 0 <= config["decomposition_strictness"] <= 1:
        raise ValueError("decomposition_strictness must be between 0 and 1")

    if not 0 <= config["lc_cycle_max_bp_fraction"] <= 1:
        raise ValueError("lc_cycle_max_bp_fraction must be between 0 and 1")

    if not 0 <= config["lc_cycle_max_breakend_fraction"] <= 1:
        raise ValueError("lc_cycle_max_breakend_fraction must be between 0 and 1")

    if not 0 <= config["cycCut"] <= 1:
        raise ValueError("cycCut must be between 0 and 1")

    if not 0 <= config["compCut"] <= 1:
        raise ValueError("compCut must be between 0 and 1")

    if not 0 <= config["known_false_min_score"] <= 1:
        raise ValueError("known_false_min_score must be between 0 and 1")

    if not 0 <= config["known_false_min_jaccard"] <= 1:
        raise ValueError("known_false_min_jaccard must be between 0 and 1")

    if not 0 <= config["known_false_min_copy_share"] <= 1:
        raise ValueError("known_false_min_copy_share must be between 0 and 1")

    if config["known_false_private_sv_max_cn"] < 0:
        raise ValueError("known_false_private_sv_max_cn must be at least 0")

    return True


def load_config(config_file=None, outloc=None):
    """
    Load configuration from file and validate it.

    Args:
        config_file (str, optional): Path to custom config file. If None, uses default.
        outloc (str, optional): Output location (currently unused but kept for compatibility)

    Returns:
        dict: Validated configuration
    """
    if config_file is None:
        # This will create/update the default config if needed
        config_path = create_default_config_file()
    else:
        config_path = str(config_file) if HAS_PATHLIB and isinstance(config_file, Path) else config_file
        if not os.path.exists(config_path):
            raise FileNotFoundError("Config file not found: {}".format(config_path))

    # Load the config file
    with open(config_path, 'r') as f:
        config = json.load(f)

    # Validate and fill in any missing values
    validate_config(config)

    return config
