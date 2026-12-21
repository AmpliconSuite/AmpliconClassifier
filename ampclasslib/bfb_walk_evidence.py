"""Native BFB evidence from the walks (cycles and paths) of a decomposition.

Each walk is normalized, each step of it labelled, and the labels summed over the amplicon, weighted by walk
copy count. cycles_file_bfb_props() in amplicon_classifier.py applies the gate (BFBEvidence.passes_gate) and turns the
summary into the proportions classifyBFB() scores.
"""
from dataclasses import dataclass, field

from ampclasslib.ac_util import ConfigVars, get_diff, isCircular, min_max_cycle_posns

FOLDBACK = "foldback"        # same chromosome, opposite orientation, ends < fb_dist_cut apart
DISTAL = "distal"            # any other SV junction (incl. interchromosomal, wide inversions and, with
                             # bfb_skip_simple_inversions, simple ones)
REFERENCE = "reference"      # reference-adjacent step, or a gap <= tot_min_del
ENCOMPASSED = "encompassed"  # the walk's first and last positions are joined by an everted edge
SKIPPED = "skipped"          # both segments < minCycleSize (for a foldback: both reference-contiguous runs)

def seg_len(s, segSeqD):
    return segSeqD[abs(s)][2] - segSeqD[abs(s)][1]


def walk_size(walk, segSeqD):
    return sum(seg_len(s, segSeqD) for s in walk)


def reference_contiguous(a, b, segSeqD):
    """True if b continues a in the reference, in the same orientation (CycleExtractor walks list each graph
    segment; AA cycles files merge such neighbors into one segment)."""
    if a == 0 or b == 0 or (a > 0) != (b > 0) or segSeqD[abs(a)][0] != segSeqD[abs(b)][0]:
        return False
    if a > 0:
        return segSeqD[b][1] - segSeqD[a][2] in (0, 1)
    return segSeqD[-a][1] - segSeqD[-b][2] in (0, 1)


def run_lengths(walk, segSeqD):
    """For each index of the walk: the length of the reference-contiguous run of segments ending there (left) and
    starting there (right)."""
    n = len(walk)
    left, right = [0] * n, [0] * n
    for i in range(n):
        left[i] = seg_len(walk[i], segSeqD)
        if i and reference_contiguous(walk[i - 1], walk[i], segSeqD):
            left[i] += left[i - 1]
    for i in range(n - 1, -1, -1):
        right[i] = seg_len(walk[i], segSeqD)
        if i < n - 1 and reference_contiguous(walk[i], walk[i + 1], segSeqD):
            right[i] += right[i + 1]
    return left, right


def normalize_walk(walk, segSeqD):
    """The walk as scored: closed walks repeat their first segment at the end, segments of <= 1 bp (incl. the
    source segment 0) are dropped, and < 1 kbp out-and-back excursions (neighbors rejoin within fb_dist_cut,
    e.g. a small insertion at a foldback) are elided so the underlying foldback is seen."""
    w = list(walk)
    if w[0] != 0:
        w.append(w[0])

    w = [x for x in w if seg_len(x, segSeqD) > 1]
    if not w:
        return w

    is_closed = len(w) > 1 and w[0] == w[-1]
    core = w[:-1] if is_closed else w
    if len(core) > 2:
        kept = []
        for i, x in enumerate(core):
            d = get_diff(core[i - 1], core[(i + 1) % len(core)], segSeqD)
            if seg_len(x, segSeqD) < 1000 and d is not None and d < ConfigVars.fb_dist_cut:
                continue
            kept.append(x)

        if kept and len(kept) < len(core):
            w = (kept + [kept[0]]) if is_closed else kept

    return w


def everted_edge_keys(graphf, add_chr_tag):
    """(chrom1, pos1, chrom2, pos2) of every discordant + -> - edge in the graph."""
    keys = set()
    with open(graphf) as infile:
        for line in infile:
            if line.startswith("discordant"):
                s1, s2 = line.rsplit()[1].rsplit("->")
                c1, p1 = s1.rsplit(":")[0], s1.rsplit(":")[1]
                c2, p2 = s2.rsplit(":")[0], s2.rsplit(":")[1]
                if add_chr_tag and not c1.startswith('chr'):
                    c1 = "chr" + c1
                    c2 = "chr" + c2

                if p1[-1] == "+" and p2[-1] == "-":
                    keys.add((c1, int(p1[:-1]), c2, int(p2[:-1])))

    return keys


def walk_encompasses_amplicon(walk, segSeqD, everted_keys):
    """True if an everted edge joins the end of the walk's highest segment to the start of its lowest."""
    if not isCircular(walk):
        return False

    _, _, (ca, pal), (cb, pbr) = min_max_cycle_posns(walk, segSeqD)
    return (cb, pbr, ca, pal) in everted_keys


def simple_inversion_steps(walk, segSeqD, steps):
    """Indices of the foldback steps that are the two junctions of a simple inversion: the walk enters a run of
    reference-contiguous segments from its far end, crosses it reversed and continues past it in the original
    orientation (1+,2-,3+). Such a junction pair copies the run once, unlike a foldback that returns over the
    sequence it came from. At most 10% of the run may be copied twice, and at most tot_min_del bp be lost, at
    either junction."""
    is_closed = len(walk) > 1 and walk[0] == walk[-1]
    core = walk[:-1] if is_closed else walk
    n = len(core)
    junctions = [k for k in range(len(steps)) if not reference_contiguous(walk[k], walk[k + 1], segSeqD)]
    pairs = list(zip(junctions[:-1], junctions[1:]))
    if is_closed and len(junctions) > 1:
        pairs.append((junctions[-1], junctions[0] + n))

    found = set()
    for i, j in pairs:
        if steps[i][0] != FOLDBACK or steps[j % n][0] != FOLDBACK:
            continue

        run = [core[k % n] for k in range(i + 1, j + 1)]
        before, after = core[i], core[(j + 1) % n]
        if before < 0:  # view the walk in its other direction, so that the flanks are forward
            before, run, after = -after, [-x for x in reversed(run)], -before
        if not (before > 0 and after > 0 and all(x < 0 for x in run)):
            continue

        max_overlap = 0.1 * walk_size(run, segSeqD)
        left_gap = segSeqD[-run[-1]][1] - segSeqD[before][2]
        right_gap = segSeqD[after][1] - segSeqD[-run[0]][2]
        if all(-max_overlap <= gap <= ConfigVars.tot_min_del for gap in (left_gap, right_gap)):
            found.update((i, j % n))

    return found


def label_walk_steps(walk, segSeqD, everted_keys):
    """[(label, interchromosomal)] for each step of a normalized walk."""
    steps = []
    encompassed = None
    runs = None
    for i, (a, b) in enumerate(zip(walk[:-1], walk[1:])):
        same_chrom = segSeqD[abs(a)][0] == segSeqD[abs(b)][0]
        diff = get_diff(a, b, segSeqD)
        is_foldback = a * b < 0 and same_chrom and diff is not None and diff < ConfigVars.fb_dist_cut
        if seg_len(a, segSeqD) < ConfigVars.minCycleSize and seg_len(b, segSeqD) < ConfigVars.minCycleSize:
            # a foldback between two short segments still counts if the runs of reference-contiguous segments
            # on either side of it are long enough
            if not is_foldback:
                steps.append((SKIPPED, False))
                continue
            if runs is None:
                runs = run_lengths(walk, segSeqD)
            if runs[0][i] < ConfigVars.minCycleSize and runs[1][i + 1] < ConfigVars.minCycleSize:
                steps.append((SKIPPED, False))
                continue
            if encompassed is None:
                encompassed = walk_encompasses_amplicon(walk, segSeqD, everted_keys)
            steps.append((SKIPPED if encompassed else FOLDBACK, False))
            continue

        if encompassed is None:
            encompassed = walk_encompasses_amplicon(walk, segSeqD, everted_keys)

        if encompassed:
            steps.append((ENCOMPASSED, False))
            continue

        if a * b < 0 and same_chrom:
            label = FOLDBACK if diff is not None and diff < ConfigVars.fb_dist_cut else DISTAL
        elif diff is None or diff > ConfigVars.tot_min_del:
            label = DISTAL
        else:
            label = REFERENCE

        steps.append((label, not same_chrom and a != 0 and b != 0))

    if ConfigVars.bfb_skip_simple_inversions:
        for k in simple_inversion_steps(walk, segSeqD, steps):
            steps[k] = (DISTAL, False)

    return steps


@dataclass
class BFBEvidence:
    foldback_weight: float = 0.0      # sum over foldback steps of walk CN
    distal_weight: float = 0.0        # sum over distal steps of walk CN
    linear_weight: float = 0.0        # CN of open walks > 100 kbp without SV steps
    bfb_walk_weight: float = 0.0      # CN of BFB walks
    nonbfb_cycle_weight: float = 0.0  # CN of closed non-BFB walks > 30 kbp
    bfb_foldbacks: int = 0            # foldback steps in BFB walks
    bfb_inds: list = field(default_factory=list)
    nonbfb_cycle_inds: list = field(default_factory=list)

    def passes_gate(self):
        return (self.foldback_weight > ConfigVars.min_fb_break_weight and len(self.bfb_inds) >= ConfigVars.min_bfb_walks
                and self.bfb_foldbacks >= ConfigVars.min_bfb_foldbacks)

    def proportions(self):
        """(foldback share of break weight, distal share of break weight, BFB share of walk weight). The break
        weight includes linear_weight scaled by bfb_linear_walk_weight."""
        tot = float(self.foldback_weight + self.distal_weight + ConfigVars.bfb_linear_walk_weight * self.linear_weight)
        return (self.foldback_weight / tot, self.distal_weight / tot,
                self.bfb_walk_weight / (self.nonbfb_cycle_weight + self.bfb_walk_weight))


def summarize_bfb_evidence(cycleList, segSeqD, cycleCNs, everted_keys):
    """BFBEvidence over all walks. A BFB walk has a foldback step and neither an interchromosomal step nor an
    everted edge joining its ends. With bfb_allow_interchrom_walks, an amplicon without any such walk uses its
    foldback walks that have an interchromosomal step instead."""
    ev = BFBEvidence()
    interchrom_fb = []  # (walk index, CN, foldback steps)
    for ind, ocycle in enumerate(cycleList):
        walk = normalize_walk(ocycle, segSeqD)
        if not walk:
            continue

        cn = cycleCNs[ind]
        foldbacks = 0
        any_sv = any_interchrom = encompassed = False
        for label, interchrom in label_walk_steps(walk, segSeqD, everted_keys):
            if label == FOLDBACK:
                ev.foldback_weight += cn
                foldbacks += 1
            elif label == DISTAL:
                ev.distal_weight += cn
            any_sv |= label in (FOLDBACK, DISTAL, ENCOMPASSED)
            any_interchrom |= interchrom
            encompassed |= label == ENCOMPASSED

        size = walk_size(ocycle, segSeqD)
        if ocycle[0] == 0 and not any_sv and size > 100000:
            ev.linear_weight += cn

        if foldbacks and any_interchrom and not encompassed:
            interchrom_fb.append((ind, cn, foldbacks))

        if foldbacks and not any_interchrom and not encompassed:
            ev.bfb_inds.append(ind)
            ev.bfb_walk_weight += cn
            ev.bfb_foldbacks += foldbacks
        elif ocycle[0] != 0 and size > 30000:
            ev.nonbfb_cycle_weight += cn
            ev.nonbfb_cycle_inds.append(ind)

    if ConfigVars.bfb_allow_interchrom_walks and not ev.bfb_inds:
        for ind, cn, foldbacks in interchrom_fb:
            ev.bfb_inds.append(ind)
            ev.bfb_walk_weight += cn
            ev.bfb_foldbacks += foldbacks
            if ind in ev.nonbfb_cycle_inds:
                ev.nonbfb_cycle_inds.remove(ind)
                ev.nonbfb_cycle_weight -= cn

    return ev
