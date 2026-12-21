#!/usr/bin/env python3

"""
Find classified features that match a curated list of known false amplicons.

Known false amplicons are events seen with the same structure in many unrelated people, including in
their normal tissue: germline CNV polymorphisms, segmental duplications and reference problems. The
curated events live in ampclasslib/resources/known_false_events_<ref>.tsv. One GRCh37 list, stored with
bare chromosome names, serves both hg19 and GRCh37. amplicon_classifier.py removes matching features from
its outputs (remove_features, shared with --filter_similar) and logs each removal with the event ID.

A feature matches an event when either test passes.

Stored-row test (one stored row of the event is enough):
  - Feature SVs on one chromosome spanning at most known_false_max_ignored_sv_size bp (any orientation)
    are ignored for the no-SV test below.
  - If the feature has no other SVs: the segment Jaccard index against the row is at least
    known_false_min_jaccard. This applies to any feature class and to rows with or without SVs.
  - Otherwise, or if that fails against a row with SVs: the AC similarity score
    (amplicon_similarity.symScore) is at least known_false_min_score.

Footprint test (event model), for events in resources/known_false_footprints_<ref>.tsv. Each such event
has a footprint (DNA amplified in several unrelated people carrying the event, plus its stored rows) and
a junction set (pairs of windows, one per SV end, with the orientation of each end):
  - copy share: of the feature's copies above CN 4.5, summed as bp x (CN - 4.5) over its segments, at
    least known_false_min_copy_share lies in the footprint; and
  - every feature SV larger than known_false_max_ignored_sv_size that is not in the junction set has
    CN below known_false_private_sv_max_cn.
Footprint files are built outside AC from the event list and cohort AC runs. Without one, only the
stored-row test runs.
"""

import logging
import os
from collections import defaultdict

from intervaltree import IntervalTree

from ampclasslib.ac_io import parse_bpg
from ampclasslib.ac_util import breakpoint
from ampclasslib.amplicon_similarity import symScore, jaccard_sim_seq, d as SV_TOLERANCE, cn_cut, min_de_size

logger = logging.getLogger(__name__)

# reference -> event list reference. One GRCh37 list serves hg19 and GRCh37.
EVENT_LIST_REFS = {"GRCh38": "GRCh38", "GRCh38_viral": "GRCh38", "hg19": "GRCh37", "GRCh37": "GRCh37"}
# event lists stored with bare chromosome names ("6", not "chr6"); feature names are stripped to match
BARE_CHROM_LIST_REFS = {"GRCh37"}
EVALUATED_FEATURE_TYPES = {"ecDNA", "BFB", "Complex-non-cyclic", "Linear", "FAN"}
FOOTPRINT_HEADER = ["event_id", "kind", "region", "partner_region", "orientation", "people"]
JUNCTION_KINDS = {"junction", "segdup_junction"}
# copies are counted above this CN, the amplification cutoff used when features are parsed
COPY_BASE_CN = cn_cut


class KnownFalseRow(object):
    def __init__(self, event_id, segments, svs, segment_tree, breakpoints):
        self.event_id = event_id
        self.segments = segments
        self.svs = svs
        self.segment_tree = segment_tree
        self.breakpoints = breakpoints


class EventModel(object):
    """Footprint and junction set of one event."""

    def __init__(self, event_id):
        self.event_id = event_id
        self.footprint = defaultdict(IntervalTree)  # half-open intervals
        # each junction: ((chrom, start, end, dir), (chrom, start, end, dir)); windows are closed intervals
        self.junctions = []
        self.junction_index = defaultdict(IntervalTree)

    def add_footprint(self, chrom, start, end):
        self.footprint[chrom].addi(start, end)

    def add_junction(self, end1, end2):
        k = len(self.junctions)
        self.junctions.append((end1, end2))
        for side, (chrom, start, end, _) in enumerate((end1, end2)):
            self.junction_index[chrom].addi(start, end + 1, (k, side))

    def finalize(self):
        for tree in self.footprint.values():
            tree.merge_overlaps()

    def footprint_overlap(self, chrom, start, end):
        tree = self.footprint.get(chrom)
        if not tree:
            return 0
        return sum(min(end, iv.end) - max(start, iv.begin) for iv in tree[start:end])

    def has_junction(self, bp):
        """True when both ends of bp fall in the two windows of one stored junction, orientations matching."""
        ends = ((bp.lchrom, bp.lpos, bp.ldir), (bp.rchrom, bp.rpos, bp.rdir))
        for a in (0, 1):
            chrom, pos, direction = ends[a]
            other_chrom, other_pos, other_dir = ends[1 - a]
            for hit in self.junction_index.get(chrom, IntervalTree())[pos]:
                k, side = hit.data
                window, partner = self.junctions[k][side], self.junctions[k][1 - side]
                if window[3] != direction:
                    continue
                if partner[0] == other_chrom and partner[1] <= other_pos <= partner[2] and partner[3] == other_dir:
                    return True
        return False


class KnownFalseEventList(object):
    def __init__(self, version, reference, rows, path, models=None, footprint_path=None):
        self.version = version
        self.reference = reference
        self.rows = rows
        self.path = path
        self.bare_chroms = reference in BARE_CHROM_LIST_REFS
        self.models = models or {}
        self.footprint_path = footprint_path
        self.index = defaultdict(IntervalTree)
        for ind, row in enumerate(rows):
            for chrom, tree in row.segment_tree.items():
                for iv in tree:
                    self.index[chrom].addi(iv.begin, iv.end, ind)
        self.footprint_index = defaultdict(IntervalTree)
        for event_id, model in self.models.items():
            for chrom, tree in model.footprint.items():
                for iv in tree:
                    self.footprint_index[chrom].addi(iv.begin, iv.end, event_id)

    def candidate_rows(self, segment_tree):
        hits = set()
        for chrom, tree in segment_tree.items():
            for iv in tree:
                for hit in self.index[chrom][iv.begin:iv.end]:
                    hits.add(hit.data)

        return [self.rows[i] for i in sorted(hits)]

    def candidate_models(self, segment_tree):
        hits = set()
        for chrom, tree in segment_tree.items():
            for iv in tree:
                for hit in self.footprint_index[chrom][iv.begin:iv.end]:
                    hits.add(hit.data)

        return [self.models[e] for e in sorted(hits, key=event_sort_key)]


def resource_path(ref, kind):
    list_ref = EVENT_LIST_REFS.get(ref)
    if list_ref is None:
        return None

    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "resources",
                        "known_false_{}_{}.tsv".format(kind, list_ref))


def event_list_path(ref):
    return resource_path(ref, "events")


def footprint_path(ref):
    return resource_path(ref, "footprints")


def _parse_position(text):
    chrom, rest = text.rsplit(":", 1)
    return chrom, int(rest[:-1]), rest[-1]


def parse_region(text):
    chrom, span = text.rsplit(":", 1)
    start, end = (int(x) for x in span.split("-"))
    return chrom, start, end


def parse_segments(text):
    tree = defaultdict(IntervalTree)
    for seg in text.split(";"):
        chrom, start, end = parse_region(seg)
        if end <= start:
            raise ValueError("Bad segment {}".format(seg))
        tree[chrom].addi(start, end)

    return tree


def parse_svs(text):
    if text in (".", ""):
        return []

    bps = []
    for sv in text.split(";"):
        left, right = sv.split("->")
        lchrom, lpos, ldir = _parse_position(left)
        rchrom, rpos, rdir = _parse_position(right)
        bps.append(breakpoint(lchrom, lpos, rchrom, rpos, ldir=ldir, rdir=rdir))

    return bps


def _read_table(path):
    """Yield ("meta", key, value) for '#key<TAB>value' lines and ("row", dict) for data lines."""
    header = None
    with open(path) as infile:
        for line in infile:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                fields = line[1:].split("\t")
                if len(fields) > 1:
                    yield "meta", fields[0], fields[1]
                continue

            fields = line.split("\t")
            if header is None:
                header = fields
                continue

            yield "row", dict(zip(header, fields))


def read_event_list(path, footprints=None):
    """Read an event list, and the footprint file at path footprints when given."""
    meta, rows = {}, []
    for item in _read_table(path):
        if item[0] == "meta":
            meta[item[1]] = item[2]
            continue

        fd = item[1]
        seg_tree, bps = parse_segments(fd["segments"]), parse_svs(fd["svs"])
        if meta.get("reference") in BARE_CHROM_LIST_REFS:
            seg_tree, bps = strip_chr_tree(seg_tree), strip_chr_breakpoints(bps)
        rows.append(KnownFalseRow(fd["event_id"], fd["segments"], fd["svs"], seg_tree, bps))

    version, reference = meta.get("list_version", "NA"), meta.get("reference", "NA")
    models = read_footprints(footprints, reference, version, {row.event_id for row in rows}) if footprints else None
    return KnownFalseEventList(version, reference, rows, path, models, footprints)


def read_footprints(path, reference, list_version, event_ids):
    """Read a footprint file into {event_id: EventModel}."""
    meta, models = {}, {}
    bare = reference in BARE_CHROM_LIST_REFS
    for item in _read_table(path):
        if item[0] == "meta":
            meta[item[1]] = item[2]
            continue

        fd = item[1]
        event_id, kind = fd["event_id"], fd["kind"]
        model = models.setdefault(event_id, EventModel(event_id))
        chrom, start, end = parse_region(fd["region"])
        if bare:
            chrom = strip_chr(chrom)
        if kind == "footprint":
            model.add_footprint(chrom, start, end)
        elif kind in JUNCTION_KINDS:
            chrom2, start2, end2 = parse_region(fd["partner_region"])
            if bare:
                chrom2 = strip_chr(chrom2)
            orientation = fd["orientation"]
            model.add_junction((chrom, start, end, orientation[0]), (chrom2, start2, end2, orientation[1]))
        else:
            raise ValueError("Unknown footprint row kind '{}' in {}".format(kind, path))

    if meta.get("reference", reference) != reference:
        raise ValueError("Footprint file {} is for reference {}, the event list for {}".format(
            path, meta.get("reference"), reference))
    if meta.get("event_list_version", list_version) != list_version:
        logger.warning("Footprint file {} was built from event list version {}, but the list is version {}".format(
            path, meta.get("event_list_version"), list_version))
    unknown = sorted(set(models) - event_ids, key=event_sort_key)
    if unknown:
        logger.warning("Footprint file {} has events missing from the event list: {}".format(path, ",".join(unknown)))

    for model in models.values():
        model.finalize()

    return models


def load_event_list(ref):
    path = event_list_path(ref)
    if path is None or not os.path.exists(path):
        return None

    fp = footprint_path(ref)
    return read_event_list(path, fp if os.path.exists(fp) else None)


def strip_chr(chrom):
    return chrom[3:] if chrom.startswith("chr") else chrom


def strip_chr_tree(tree):
    out = defaultdict(IntervalTree)
    for chrom, ivs in tree.items():
        for iv in ivs:
            out[strip_chr(chrom)].addi(iv.begin, iv.end, iv.data)

    return out


def strip_chr_breakpoints(bps):
    return [breakpoint(strip_chr(bp.lchrom), bp.lpos, strip_chr(bp.rchrom), bp.rpos, cn=bp.cn, support=bp.support,
                       ldir=bp.ldir, rdir=bp.rdir, homlen=bp.homlen, homseq=bp.homseq) for bp in bps]


def is_small_sv(bp, max_size):
    return bp.lchrom == bp.rchrom and abs(bp.rpos - bp.lpos) <= max_size


def match_row(feature_bps, feature_tree, row, min_score, min_jaccard, max_ignored_sv_size):
    """Return (flag, score, jaccard) for one feature against one stored row."""
    jaccard = jaccard_sim_seq(feature_tree, row.segment_tree)[0]
    score = symScore(feature_bps, row.breakpoints, feature_tree, row.segment_tree, SV_TOLERANCE)[0]
    no_large_sv = all(is_small_sv(bp, max_ignored_sv_size) for bp in feature_bps)
    if no_large_sv and jaccard >= min_jaccard:
        return True, score, jaccard
    if no_large_sv and not row.breakpoints:
        return False, score, jaccard
    return score >= min_score, score, jaccard


def copy_share(feature_tree, model):
    """Share of the feature's copies above COPY_BASE_CN, bp x (CN - COPY_BASE_CN), inside the footprint."""
    total, inside = 0.0, 0.0
    for chrom, tree in feature_tree.items():
        for iv in tree:
            if iv.data is None:
                continue
            weight = iv.data - COPY_BASE_CN
            total += (iv.end - iv.begin) * weight
            inside += model.footprint_overlap(chrom, iv.begin, iv.end) * weight

    return inside / total if total > 0 else 0.0


def match_model(feature_bps, feature_tree, model, min_copy_share, max_ignored_sv_size, private_sv_max_cn):
    """Return (flag, copy share) for one feature against one event's footprint and junction set."""
    share = copy_share(feature_tree, model)
    if share < min_copy_share:
        return False, share
    for bp in feature_bps:
        if is_small_sv(bp, max_ignored_sv_size) or model.has_junction(bp):
            continue
        if bp.cn is not None and bp.cn >= private_sv_max_cn:
            return False, share

    return True, share


def match_feature(feature_bps, feature_tree, event_list, min_score, min_jaccard, max_ignored_sv_size,
                  min_copy_share, private_sv_max_cn):
    """
    Match one parsed feature against the event list.

    Returns (matched_event_ids, best_score, best_jaccard, best_copy_share, match_basis).
    best_score and best_jaccard come from the best-matching stored row (flagged rows first), or are None
    when no row overlaps the feature. best_copy_share is the highest copy share over the events whose
    footprint the feature overlaps (flagged events first), or None. match_basis is "row", "footprint",
    "both" or None, by which test flagged the feature for any event.
    """
    best = None
    row_events = set()
    for row in event_list.candidate_rows(feature_tree):
        flag, score, jaccard = match_row(feature_bps, feature_tree, row, min_score, min_jaccard,
                                         max_ignored_sv_size)
        if flag:
            row_events.add(row.event_id)
        key = (flag, score, jaccard)
        if best is None or key > best:
            best = key

    best_share = None
    model_events = set()
    for model in event_list.candidate_models(feature_tree):
        flag, share = match_model(feature_bps, feature_tree, model, min_copy_share, max_ignored_sv_size,
                                  private_sv_max_cn)
        if flag:
            model_events.add(model.event_id)
        key = (flag, share)
        if best_share is None or key > best_share:
            best_share = key

    if row_events and model_events:
        basis = "both"
    elif row_events:
        basis = "row"
    elif model_events:
        basis = "footprint"
    else:
        basis = None

    matched = sorted(row_events | model_events, key=event_sort_key)
    score, jaccard = (best[1], best[2]) if best else (None, None)
    share = best_share[1] if best_share else None
    return matched, score, jaccard, share, basis


def event_sort_key(event_id):
    try:
        return 0, int(event_id), ""
    except ValueError:
        return 1, 0, event_id


def _intervals_to_tree(interval_dict):
    tree = defaultdict(IntervalTree)
    for chrom, ivs in interval_dict.items():
        for iv in ivs:
            if hasattr(iv, "begin"):
                tree[chrom].addi(iv.begin, iv.end)
            else:
                tree[chrom].addi(iv[0], iv[1])

    return tree


NO_MATCH = ([], None, None, None, None)


def parse_feature(info, lcD, add_chr_tag, bare_chroms):
    """Parse a registered feature's graph over its intervals. Returns (bps, seg_tree) with CN as interval data."""
    subset = _intervals_to_tree(info["intervals"])
    bps, seg_tree = parse_bpg(info["graph_path"], add_chr_tag, lcD, subset_ivald=subset, cn_cut=cn_cut,
                              cg5D=None, min_de=0, min_de_size=min_de_size)
    if bare_chroms:
        bps, seg_tree = strip_chr_breakpoints(bps), strip_chr_tree(seg_tree)
    return bps, seg_tree


def match_known_false_features(feature_registry, event_list, lcD, add_chr_tag, min_score, min_jaccard,
                              max_ignored_sv_size, min_copy_share, private_sv_max_cn):
    """
    Match every evaluated feature in the registry against the event list.

    Returns {feature_id: (matched_event_ids, best_score, best_jaccard, best_copy_share, match_basis)} for
    features of the evaluated types. Graphs are parsed with their own chromosome names; for a bare-name list
    (GRCh37, also used for hg19) the parsed feature is then stripped of any "chr" prefix before matching.
    """
    results = {}
    for feature_id, info in feature_registry.items():
        if info["feature_type"] not in EVALUATED_FEATURE_TYPES:
            continue

        subset = _intervals_to_tree(info["intervals"])
        lookup = strip_chr_tree(subset) if event_list.bare_chroms else subset
        if not event_list.candidate_rows(lookup) and not event_list.candidate_models(lookup):
            results[feature_id] = NO_MATCH
            continue

        bps, seg_tree = parse_feature(info, lcD, add_chr_tag, event_list.bare_chroms)
        if not seg_tree:
            results[feature_id] = NO_MATCH
            continue

        results[feature_id] = match_feature(bps, seg_tree, event_list, min_score, min_jaccard,
                                            max_ignored_sv_size, min_copy_share, private_sv_max_cn)

    return results


def format_event_ids(event_ids):
    return ",".join(event_ids) if event_ids else "None"


def _fmt(value):
    return "NA" if value is None else "{:.3f}".format(value)


def describe_match(result):
    """One-line description of a match result, for the log."""
    event_ids, score, jaccard, share, basis = result
    return "event {}; basis {}; row score {}, row Jaccard {}, footprint copy share {}".format(
        format_event_ids(event_ids), basis if basis else "None", _fmt(score), _fmt(jaccard), _fmt(share))


def summarize(results):
    per_event = defaultdict(int)
    per_basis = defaultdict(int)
    n_flagged = 0
    for event_ids, _, _, _, basis in results.values():
        if event_ids:
            n_flagged += 1
            per_basis[basis] += 1
            for event_id in event_ids:
                per_event[event_id] += 1

    return n_flagged, per_event, per_basis
