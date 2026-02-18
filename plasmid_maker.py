#!/usr/bin/env python3
"""
Universal Plasmid Maker
=======================
A bioinformatics CLI tool that automates the creation of plasmid vectors
tailored for specific organisms.

Given a DNA sequence (genome or plasmid) and a design specification, this tool:
  1. Identifies the Origin of Replication (ORI) via GC-skew analysis & DnaA-box scanning
  2. Parses the design file for restriction sites (MCS) and selectable markers
  3. Assembles or modifies a plasmid according to the design
  4. Outputs the resulting plasmid as a FASTA file

Usage:
    python plasmid_maker.py -i <input.fa> -d <design.txt> [-m <markers.tab>] [-o <output.fa>]

Test:
    python plasmid_maker.py -i pUC19.fa -d Design_pUC19.txt -m markers.tab -o Output.fa
"""

import argparse
import sys
import re
import math
from typing import Dict, List, Tuple, Optional, Set


# ═══════════════════════════════════════════════════════════════════════════════
# Restriction Enzyme Recognition Sequence Database
# ═══════════════════════════════════════════════════════════════════════════════

ENZYME_SITES: Dict[str, str] = {
    "EcoRI":   "GAATTC",
    "BamHI":   "GGATCC",
    "HindIII": "AAGCTT",
    "PstI":    "CTGCAG",
    "KpnI":    "GGTACC",
    "SacI":    "GAGCTC",
    "SalI":    "GTCGAC",
    "XbaI":    "TCTAGA",
    "SphI":    "GCATGC",
    "NotI":    "GCGGCCGC",
    "SmaI":    "CCCGGG",
    "BsaI":    "GGTCTC",
    "BbsI":    "GAAGAC",
    "BsmBI":   "CGTCTC",
    "NdeI":    "CATATG",
    "XhoI":    "CTCGAG",
    "NcoI":    "CCATGG",
    "EcoRV":   "GATATC",
}

DNAA_BOX_CONSENSUS = "TTATCCACA"

# Representative marker gene sequences for de-novo plasmid assembly.
# In a production tool these would come from a curated sequence database;
# here we store the well-characterised bla (AmpR) and nptII (KanR) ORFs
# commonly found in cloning vectors such as pUC19 and pET.
BUILTIN_MARKER_SEQS: Dict[str, str] = {
    "Ampicillin": (
        "ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCGGCATTTTGCCTTCCTG"
        "TTTTTGCTCACCCAGAAACGCTGGTGAAAGTAAAAGATGCTGAAGATCAGTTGGGTGCACG"
        "AGTGGGTTACATCGAACTGGATCTCAACAGCGGTAAGATCCTTGAGAGTTTTCGCCCCGAA"
        "GAACGTTTTCCAATGATGAGCACTTTTAAAGTTCTGCTATGTGGCGCGGTATTATCCCGTA"
        "TTGACGCCGGGCAAGAGCAACTCGGTCGCCGCATACACTATTCTCAGAATGACTTGGTTGA"
        "GTACTCACCAGTCACAGAAAAGCATCTTACGGATGGCATGACAGTAAGAGAATTATGCAGT"
        "GCTGCCATAACCATGAGTGATAACACTGCGGCCAACTTACTTCTGACAACGATCGGAGGAC"
        "CGAAGGAGCTAACCGCTTTTTTGCACAACATGGGGGATCATGTAACTCGCCTTGATCGTTG"
        "GGAACCGGAGCTGAATGAAGCCATACCAAACGACGAGCGTGACACCACGATGCCTGTAGCA"
        "ATGGCAACAACGTTGCGCAAACTATTAACTGGCGAACTACTTACTCTAGCTTCCCGGCAAC"
        "AATTAATAGACTGGATGGAGGCGGATAAAGTTGCAGGACCACTTCTGCGCTCGGCCCTTCC"
        "GGCTGGCTGGTTTATTGCTGATAAATCTGGAGCCGGTGAGCGTGGGTCTCGCGGTATCATT"
        "GCAGCACTGGGGCCAGATGGTAAGCCCTCCCGTATCGTAGTTATCTACACGACGGGGAGTC"
        "AGGCAACTATGGATGAACGAAATAGACAGATCGCTGAGATAGGTGCCTCACTGATTAAGCA"
        "TTGGTAA"
    ),
    "Kanamycin": (
        "ATGATTGAACAAGATGGATTGCACGCAGGTTCTCCGGCCGCTTGGGTGGAGAGGCTATTCG"
        "GCTATGACTGGGCACAACAGACAATCGGCTGCTCTGATGCCGCCGTGTTCCGGCTGTCAGC"
        "GCAGGGGCGCCCGGTTCTTTTTGTCAAGACCGACCTGTCCGGTGCCCTGAATGAACTGCAG"
        "GACGAGGCAGCGCGGCTATCGTGGCTGGCCACGACGGGCGTTCCTTGCGCAGCTGTGCTCG"
        "ACGTTGTCACTGAAGCGGGAAGGGACTGGCTGCTATTGGGCGAAGTGCCGGGGCAGGATCT"
        "CCTGTCATCTCACCTTGCTCCTGCCGAGAAAGTATCCATCATGGCTGATGCAATGCGGCGG"
        "CTGCATACGCTTGATCCGGCTACCTGCCCATTCGACCACCAAGCGAAACATCGCATCGAGC"
        "GAGCACGTACTCGGATGGAAGCCGGTCTTGTCGATCAGGATGATCTGGACGAAGAGCATCA"
        "GGGGCTCGCGCCAGCCGAACTGTTCGCCAGGCTCAAGGCGCGCATGCCCGACGGCGAGGA"
        "TCTCGTCGTGACCCATGGCGATGCCTGCTTGCCGAATATCATGGTGGAAAATGGCCGCTTT"
        "TCTGGATTCATCGACTGTGGCCGGCTGGGTGTGGCGGACCGCTATCAGGACATAGCGTTGG"
        "CTACCCGTGATATTGCTGAAGAGCTTGGCGGCGAATGGGCTGACCGCTTCCTCGTGCTTTA"
        "CGGTATCGCCGCTCCCGATTCGCAGCGCATCGCCTTCTATCGCCTTCTTGACGAGTTCTTC"
        "TGA"
    ),
    "Chloramphenicol": (
        "ATGGAGAAAAAAATCACTGGATATACCACCGTTGATATATCCCAATGGCATCGTAAAGAACA"
        "TTTTGAGGCATTTCAGTCAGTTGCTCAATGTACCTATAACCAGACCGTTCAGCTGGATATT"
        "ACGGCCTTTTTAAAGACCGTAAAGAAAAATAAGCACAAGTTTTATCCGGCCTTTATTCACAT"
        "TCTTGCCCGCCTGATGAATGCTCATCCGGAATTCCGTATGGCAATGAAAGACGGTGAGCTG"
        "GTGATATGGGATAGTGTTCACCCTTGTTACACCGTTTTCCATGAGCAAACTGAAACGTTTT"
        "CATCGCTCTGGAGTGAATACCACGACGATTTCCGGCAGTTTCTACACATATATTCGCAAGAT"
        "GTGGCGTGTTACGGTGAAAACCTGGCCTATTTCCCTAAAGGGTTTATTGAGAATATGTTTT"
        "TCGTCTCAGCCAATCCCTGGGTGAGTTTCACCAGTTTTGATTTAAACGTGGCCAATATGGA"
        "CAACTTCTTCGCCCCCGTTTTCACCATGGGCAAATATTATACGCAAGGCGACAAGGTGCTG"
        "ATGCCGCTGGCGATTCAGGTTCATCATGCCGTTTGTGATGGCTTCCATGTCGGCAGAATGC"
        "TTAATGAATTACAACAGTACTGCGATGAGTGGCAGGGCGGGGCGTAA"
    ),
    "Tetracycline": (
        "ATGAAATCTAACAATGCGCTCATCGTCATCCTCGGCACCGTCACCCTGGATGCTGTAGGCA"
        "TAGGCTTGGTTATGCCGGTACTGCCGGGCCTCTTGCGGGATATCGTCCATTCCGACAGCAT"
        "CGCCAGTCACTATGGCGTGCTGCTAGCGCTATATGCGTTGATGCAATTTCTATGCGCACCC"
        "GTTCTCGGAGCACTGTCCGACCGCTTTGGCCGCCGCCCAGTCCTGCTCGCTTCGCTACTTG"
        "GAGCCACTATCGACTACGCGATCATGGCGACCACACCCGTCCTGTGGATCCTCTACGCCGGA"
    ),
    "Spectinomycin": (
        "ATGAGGGAAGCGGTGATCGCCGAAGTATCGACTCAACTATCAGAGGTAGTTGGCGTCATCG"
        "AGCGCCATCTCGAACCGACGTTGCTGGCCGTACATTTGTACGGCTCCGCAGTGGATGGCGG"
        "CCTGAAGCCACACAGTGATATTGATTTGCTGGTTACGGTGACCGTAAGGCTTGATGAAACA"
        "ACGCGGCGAGCTTTGATCAACGACCTTTTGGAAACTTCGGCTTCCCCTGGAGAGAGCGAGAT"
    ),
}


# ═══════════════════════════════════════════════════════════════════════════════
# FASTA I/O
# ═══════════════════════════════════════════════════════════════════════════════

def parse_fasta(filepath: str) -> Tuple[str, str]:
    """Parse a single-record FASTA file and return (header, sequence)."""
    header = ""
    sequence_parts: List[str] = []

    with open(filepath, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    raise ValueError("Multiple records in FASTA; expected one")
                header = line[1:].strip()
            else:
                sequence_parts.append(line.upper())

    if not header:
        raise ValueError(f"No FASTA header found in {filepath}")
    if not sequence_parts:
        raise ValueError(f"No sequence data found in {filepath}")

    sequence = "".join(sequence_parts)
    invalid = set(sequence) - set("ACGTNRYSWKMBDHV")
    if invalid:
        raise ValueError(f"Invalid characters in sequence: {invalid}")

    return header, sequence


def write_fasta(filepath: str, header: str, sequence: str, line_width: int = 70):
    """Write a single record to a FASTA file."""
    with open(filepath, "w") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(sequence), line_width):
            fh.write(sequence[i : i + line_width] + "\n")
    print(f"[OUTPUT] Wrote {len(sequence)} bp to {filepath}")


# ═══════════════════════════════════════════════════════════════════════════════
# Design File Parser
# ═══════════════════════════════════════════════════════════════════════════════

def parse_design(filepath: str) -> Tuple[Dict[str, str], Dict[str, str]]:
    """
    Parse the design file.  Returns (restriction_sites, markers).

    Each line has the form:  feature_name, feature_value
    If feature_value is a known restriction enzyme name it is classified as a
    restriction site; everything else is treated as a marker / feature.
    """
    restriction_sites: Dict[str, str] = {}
    markers: Dict[str, str] = {}

    with open(filepath, "r") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = [p.strip() for p in line.split(",")]
            if len(parts) != 2:
                print(f"[WARNING] Skipping malformed line {lineno}: {line}")
                continue
            name, value = parts
            if value in ENZYME_SITES:
                restriction_sites[name] = value
            else:
                markers[name] = value

    print(f"[DESIGN] Parsed {len(restriction_sites)} restriction site(s), "
          f"{len(markers)} marker(s)/feature(s)")
    return restriction_sites, markers


# ═══════════════════════════════════════════════════════════════════════════════
# Markers Database Parser
# ═══════════════════════════════════════════════════════════════════════════════

def parse_markers_tab(filepath: str) -> Dict[str, dict]:
    """
    Parse the pipe-delimited markers.tab database.

    Returns {short_name: {"category", "role", "use", "recognition"}}.
    """
    markers_db: Dict[str, dict] = {}

    with open(filepath, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            # skip header / separator rows
            if "Category" in line:
                continue
            if all(c in "-| " for c in line):
                continue

            parts = [p.strip() for p in line.split("|")]
            parts = [p for p in parts if p]
            if len(parts) < 3:
                continue

            category = parts[0]
            name = parts[1]
            role = parts[2] if len(parts) > 2 else ""
            use = parts[3] if len(parts) > 3 else ""

            recognition = ""
            match = re.search(r"Recognizes\s+([ACGTRYSWKMBDHVN]+)", role)
            if match:
                recognition = match.group(1)

            markers_db[name] = {
                "category": category,
                "role": role,
                "use": use,
                "recognition": recognition,
            }

    print(f"[MARKERS DB] Loaded {len(markers_db)} entries")
    return markers_db


def lookup_marker(marker_value: str, markers_db: Dict[str, dict]) -> bool:
    """Check whether a marker type is present in the database (fuzzy match)."""
    val_lower = marker_value.lower()
    for entry_name, info in markers_db.items():
        if val_lower in entry_name.lower():
            return True
        if val_lower in info.get("role", "").lower():
            return True
        if val_lower in info.get("category", "").lower():
            return True
    return False


# ═══════════════════════════════════════════════════════════════════════════════
# ORI Finding – GC Skew Analysis
# ═══════════════════════════════════════════════════════════════════════════════

def gc_skew(sequence: str, window: int = 0, step: int = 0) -> List[Tuple[int, float]]:
    """
    Sliding-window GC skew:  (G − C) / (G + C).

    Returns [(midpoint_position, skew_value), ...].
    """
    seq_len = len(sequence)
    if window <= 0:
        window = max(50, seq_len // 50)
    if step <= 0:
        step = max(1, window // 10)

    results: List[Tuple[int, float]] = []
    for i in range(0, seq_len - window + 1, step):
        seg = sequence[i : i + window]
        g = seg.count("G")
        c = seg.count("C")
        skew_val = (g - c) / (g + c) if (g + c) > 0 else 0.0
        results.append((i + window // 2, skew_val))
    return results


def cumulative_gc_skew(sequence: str, window: int = 0, step: int = 0) -> List[Tuple[int, float]]:
    """
    Cumulative GC skew.  The global minimum marks the predicted ORI,
    the global maximum marks the predicted terminus.
    """
    skew_data = gc_skew(sequence, window, step)
    cum: List[Tuple[int, float]] = []
    running = 0.0
    for pos, val in skew_data:
        running += val
        cum.append((pos, running))
    return cum


# ═══════════════════════════════════════════════════════════════════════════════
# ORI Finding – DnaA Box Detection
# ═══════════════════════════════════════════════════════════════════════════════

def _reverse_complement(seq: str) -> str:
    comp = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
    return "".join(comp.get(c, "N") for c in reversed(seq))


def find_dnaa_boxes(sequence: str, max_mismatches: int = 2) -> List[Tuple[int, str, int]]:
    """
    Scan both strands for the 9-mer DnaA-box consensus (TTATCCACA).

    Returns [(position, matched_kmer, num_mismatches), ...].
    """
    consensus = DNAA_BOX_CONSENSUS
    rc_consensus = _reverse_complement(consensus)
    box_len = len(consensus)
    hits: List[Tuple[int, str, int]] = []

    for pattern in (consensus, rc_consensus):
        for i in range(len(sequence) - box_len + 1):
            kmer = sequence[i : i + box_len]
            mm = sum(a != b for a, b in zip(kmer, pattern))
            if mm <= max_mismatches:
                hits.append((i, kmer, mm))
    return hits


# ═══════════════════════════════════════════════════════════════════════════════
# ORI Finding – Combined Predictor
# ═══════════════════════════════════════════════════════════════════════════════

def find_ori(sequence: str) -> Tuple[int, int, dict]:
    """
    Predict the Origin of Replication by combining:
      1. Cumulative GC-skew minimum
      2. DnaA-box cluster density
      3. Local AT-richness

    Returns (ori_start, ori_end, analysis_details).
    """
    seq_len = len(sequence)
    details: dict = {}

    # Signal 1 – cumulative GC skew
    cum = cumulative_gc_skew(sequence)
    if cum:
        min_entry = min(cum, key=lambda x: x[1])
        max_entry = max(cum, key=lambda x: x[1])
        details["gc_skew_min_pos"] = min_entry[0]
        details["gc_skew_max_pos"] = max_entry[0]
        gc_ori = min_entry[0]
    else:
        gc_ori = seq_len // 2

    # Signal 2 – DnaA boxes
    dnaa_hits = find_dnaa_boxes(sequence, max_mismatches=2)
    details["dnaa_box_count"] = len(dnaa_hits)

    cluster_center = gc_ori  # fallback
    if dnaa_hits:
        positions = sorted(h[0] for h in dnaa_hits)
        cluster_window = max(500, seq_len // 10)
        best_center, best_count = positions[0], 0
        for p in positions:
            cnt = sum(1 for q in positions if abs(q - p) < cluster_window)
            if cnt > best_count:
                best_count = cnt
                best_center = p
        details["dnaa_cluster_center"] = best_center
        details["dnaa_cluster_size"] = best_count
        cluster_center = best_center

    # Signal 3 – AT richness
    at_window = max(200, seq_len // 20)
    at_step = max(1, at_window // 10)
    best_at_pos, best_at_val = 0, 0.0
    for i in range(0, seq_len - at_window + 1, at_step):
        seg = sequence[i : i + at_window]
        at = (seg.count("A") + seg.count("T")) / len(seg)
        if at > best_at_val:
            best_at_val = at
            best_at_pos = i + at_window // 2
    details["at_rich_peak_pos"] = best_at_pos
    details["at_rich_peak_val"] = round(best_at_val, 4)

    # Combine: weight GC-skew heavily, DnaA if signal is strong
    ori_center = gc_ori
    if dnaa_hits and len(dnaa_hits) >= 3:
        ori_center = (gc_ori + cluster_center) // 2

    half = min(250, seq_len // 8)
    ori_start = max(0, ori_center - half)
    ori_end = min(seq_len, ori_center + half)
    details["ori_center"] = ori_center
    details["method"] = "cumulative_gc_skew + dnaa_box_clustering + at_richness"

    print(f"[ORI] Predicted ORI region: {ori_start}–{ori_end} "
          f"({ori_end - ori_start} bp, center {ori_center})")
    print(f"[ORI] GC-skew minimum at position {gc_ori}")
    print(f"[ORI] DnaA-box hits: {len(dnaa_hits)}")
    print(f"[ORI] AT-rich peak: position {best_at_pos} ({best_at_val:.1%})")
    return ori_start, ori_end, details


# ═══════════════════════════════════════════════════════════════════════════════
# Restriction Site Operations
# ═══════════════════════════════════════════════════════════════════════════════

def find_all_restriction_sites(
    sequence: str,
    enzymes: Optional[Dict[str, str]] = None,
) -> Dict[str, List[int]]:
    """Return {enzyme_name: [positions]} for every enzyme whose site occurs in *sequence*."""
    if enzymes is None:
        enzymes = ENZYME_SITES
    found: Dict[str, List[int]] = {}
    seq_upper = sequence.upper()
    for enzyme, site in enzymes.items():
        positions: List[int] = []
        start = 0
        while True:
            idx = seq_upper.find(site.upper(), start)
            if idx == -1:
                break
            positions.append(idx)
            start = idx + 1
        if positions:
            found[enzyme] = positions
    return found


def remove_restriction_site(
    sequence: str,
    enzyme_name: str,
    site_seq: str,
    position: int,
) -> str:
    """
    Disrupt a single restriction-site occurrence by a point mutation at the
    middle base (transition preferred: A↔G, T↔C).  This keeps the sequence
    length unchanged and minimises biological impact.
    """
    transition = {"A": "G", "G": "A", "T": "C", "C": "T"}
    mut_offset = len(site_seq) // 2
    abs_pos = position + mut_offset
    old_base = sequence[abs_pos]
    new_base = transition.get(old_base, "A")
    mutated = sequence[:abs_pos] + new_base + sequence[abs_pos + 1:]
    print(f"[EDIT] Disrupted {enzyme_name} at pos {position}: "
          f"base {abs_pos} {old_base}→{new_base}")
    return mutated


# ═══════════════════════════════════════════════════════════════════════════════
# MCS Builder (for de-novo assembly)
# ═══════════════════════════════════════════════════════════════════════════════

def build_mcs(enzyme_list: List[str], spacer: str = "AAAAAA") -> str:
    """Concatenate recognition sites separated by spacers to form an MCS."""
    parts: List[str] = []
    for enz in enzyme_list:
        if enz in ENZYME_SITES:
            parts.append(ENZYME_SITES[enz])
        else:
            print(f"[WARNING] Unknown enzyme '{enz}' – skipped in MCS")
    return spacer.join(parts)


# ═══════════════════════════════════════════════════════════════════════════════
# Plasmid Modification (existing plasmid as input)
# ═══════════════════════════════════════════════════════════════════════════════

def modify_existing_plasmid(
    sequence: str,
    desired_sites: Dict[str, str],
    desired_markers: Dict[str, str],
) -> str:
    """
    Modify an existing plasmid by removing every restriction site that is
    present in the sequence but absent from the design specification.
    """
    all_sites = find_all_restriction_sites(sequence)
    desired_enzyme_set: Set[str] = set(desired_sites.values())

    print("\n  Restriction-site audit of input sequence:")
    for enz, positions in sorted(all_sites.items()):
        tag = "KEEP" if enz in desired_enzyme_set else "REMOVE"
        print(f"    {enz:10s} @ {positions}  [{tag}]")

    modified = sequence
    removed = 0

    for enz in sorted(all_sites):
        if enz in desired_enzyme_set:
            continue
        site_seq = ENZYME_SITES[enz]
        # Iterate because earlier mutations may shift absolute positions
        while True:
            idx = modified.upper().find(site_seq.upper())
            if idx == -1:
                break
            modified = remove_restriction_site(modified, enz, site_seq, idx)
            removed += 1

    print(f"\n[RESULT] Removed {removed} unwanted restriction site(s)")

    # Verification pass
    remaining = find_all_restriction_sites(modified)
    print("\n  Verification of output sequence:")
    for enz in sorted(desired_enzyme_set):
        if enz in remaining:
            print(f"    {enz:10s} ✓ present at {remaining[enz]}")
        else:
            print(f"    {enz:10s} ✗ MISSING – may have been affected by a nearby edit")
    for enz in sorted(all_sites):
        if enz not in desired_enzyme_set:
            status = "⚠ still present" if enz in remaining else "✓ removed"
            print(f"    {enz:10s} {status}")

    return modified


# ═══════════════════════════════════════════════════════════════════════════════
# Plasmid Assembly (genome / de-novo input)
# ═══════════════════════════════════════════════════════════════════════════════

def assemble_plasmid(
    ori_seq: str,
    mcs_seq: str,
    marker_seqs: Dict[str, str],
    spacer: str = "AAAAAA",
) -> str:
    """
    Stitch together a new plasmid:  ORI ── markers ── MCS (circular).

    The paper (Jain & Srivastava 2013) notes that every plasmid requires its
    ORI-associated replication machinery; we include the full extracted ORI
    region which encompasses regulatory RNAs / rep genes flanking the origin.
    """
    parts = [ori_seq, spacer]
    for name, seq in marker_seqs.items():
        parts.extend([seq, spacer])
    parts.append(mcs_seq)
    assembled = "".join(parts)
    print(f"[ASSEMBLY] Built plasmid of {len(assembled)} bp  "
          f"(ORI {len(ori_seq)} bp, MCS {len(mcs_seq)} bp, "
          f"{len(marker_seqs)} marker gene(s))")
    return assembled


def build_new_plasmid(
    input_sequence: str,
    desired_sites: Dict[str, str],
    desired_markers: Dict[str, str],
    markers_db: Dict[str, dict],
) -> str:
    """Full pipeline for building a plasmid from a host organism sequence."""

    # 1 – Find ORI
    print("\n" + "=" * 60)
    print("STEP 1: Finding Origin of Replication in host genome")
    print("=" * 60)
    ori_start, ori_end, _ = find_ori(input_sequence)
    ori_seq = input_sequence[ori_start:ori_end]

    # 2 – Build MCS
    print("\n" + "=" * 60)
    print("STEP 2: Building Multiple Cloning Site")
    print("=" * 60)
    enzyme_names = list(desired_sites.values())
    mcs_seq = build_mcs(enzyme_names)
    print(f"[MCS] {len(enzyme_names)} enzyme(s): {', '.join(enzyme_names)}  "
          f"({len(mcs_seq)} bp)")

    # 3 – Resolve marker sequences
    print("\n" + "=" * 60)
    print("STEP 3: Resolving Marker Gene Sequences")
    print("=" * 60)
    marker_seqs: Dict[str, str] = {}
    for feat_name, feat_value in desired_markers.items():
        if feat_value in BUILTIN_MARKER_SEQS:
            marker_seqs[feat_name] = BUILTIN_MARKER_SEQS[feat_value]
            print(f"  {feat_name:20s} ({feat_value}): loaded from built-in database")
        elif lookup_marker(feat_value, markers_db):
            # Marker exists in markers.tab but we lack its full sequence;
            # use a synthetic placeholder (flag for the user).
            placeholder = "ATGAAACCCGGG" + "ACGT" * 50 + "TAA"
            marker_seqs[feat_name] = placeholder
            print(f"  {feat_name:20s} ({feat_value}): found in markers.tab "
                  f"(placeholder sequence – replace with real gene)")
        else:
            print(f"  {feat_name:20s} ({feat_value}): *** NOT FOUND *** – skipped. "
                  f"Check markers.tab or add gene manually.")

    # 4 – Assemble
    print("\n" + "=" * 60)
    print("STEP 4: Assembling Plasmid")
    print("=" * 60)
    return assemble_plasmid(ori_seq, mcs_seq, marker_seqs)


# ═══════════════════════════════════════════════════════════════════════════════
# CLI Entry Point
# ═══════════════════════════════════════════════════════════════════════════════

def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Universal Plasmid Maker – automated plasmid vector construction",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python plasmid_maker.py -i pUC19.fa -d Design_pUC19.txt -m markers.tab -o Output.fa\n"
            "  python plasmid_maker.py -i ecoli_genome.fa -d my_design.txt -o new_plasmid.fa\n"
        ),
    )
    parser.add_argument("-i", "--input", required=True,
                        help="Input FASTA file (genome or plasmid)")
    parser.add_argument("-d", "--design", required=True,
                        help="Design specification file")
    parser.add_argument("-m", "--markers", default="markers.tab",
                        help="Markers database (default: markers.tab)")
    parser.add_argument("-o", "--output", default="Output.fa",
                        help="Output FASTA file (default: Output.fa)")
    parser.add_argument("--mode", choices=["auto", "modify", "build"],
                        default="auto",
                        help="Operation mode (default: auto-detect by sequence length)")

    args = parser.parse_args(argv)

    print("=" * 60)
    print("       UNIVERSAL PLASMID MAKER")
    print("=" * 60)

    # ── Parse inputs ──────────────────────────────────────────────────────────
    print(f"\n[INPUT] Reading sequence: {args.input}")
    header, sequence = parse_fasta(args.input)
    print(f"[INPUT] Header : {header}")
    print(f"[INPUT] Length : {len(sequence)} bp")

    print(f"\n[DESIGN] Reading design: {args.design}")
    restriction_sites, markers = parse_design(args.design)
    if restriction_sites:
        print(f"  Desired restriction sites: "
              f"{', '.join(restriction_sites.values())}")
    if markers:
        print(f"  Desired markers/features : "
              f"{', '.join(f'{k}={v}' for k, v in markers.items())}")

    print(f"\n[DB] Reading markers database: {args.markers}")
    markers_db = parse_markers_tab(args.markers)

    # Validate requested markers against database
    for feat_name, feat_value in markers.items():
        if not lookup_marker(feat_value, markers_db):
            print(f"[WARNING] Marker '{feat_value}' (from '{feat_name}') "
                  f"not found in {args.markers}")

    # ── Determine mode ────────────────────────────────────────────────────────
    PLASMID_THRESHOLD = 20_000
    if args.mode == "auto":
        mode = "modify" if len(sequence) < PLASMID_THRESHOLD else "build"
        kind = "plasmid" if mode == "modify" else "genome"
        print(f"\n[MODE] Auto-detected input as {kind} "
              f"({len(sequence)} bp {'<' if mode == 'modify' else '>='} "
              f"{PLASMID_THRESHOLD} bp)")
    else:
        mode = args.mode
    print(f"[MODE] Operating in {mode.upper()} mode")

    # ── ORI analysis (always performed) ───────────────────────────────────────
    print("\n" + "=" * 60)
    print("ORI ANALYSIS")
    print("=" * 60)
    ori_start, ori_end, ori_details = find_ori(sequence)

    # ── Execute ───────────────────────────────────────────────────────────────
    if mode == "modify":
        print("\n" + "=" * 60)
        print("PLASMID MODIFICATION")
        print("=" * 60)
        output_seq = modify_existing_plasmid(sequence, restriction_sites, markers)
    else:
        output_seq = build_new_plasmid(
            sequence, restriction_sites, markers, markers_db
        )

    # ── Write output ──────────────────────────────────────────────────────────
    print("\n" + "=" * 60)
    print("OUTPUT")
    print("=" * 60)
    out_header = (f"Engineered_plasmid derived_from={header.split()[0]} "
                  f"length={len(output_seq)}bp mode={mode}")
    write_fasta(args.output, out_header, output_seq)

    # ── Final summary ─────────────────────────────────────────────────────────
    final_sites = find_all_restriction_sites(output_seq)
    desired_set = set(restriction_sites.values())

    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"  Input      : {args.input} ({len(sequence)} bp)")
    print(f"  Output     : {args.output} ({len(output_seq)} bp)")
    print(f"  Mode       : {mode}")
    print(f"  ORI region : {ori_start}–{ori_end}")

    print(f"\n  Restriction sites in output:")
    for enz in sorted(desired_set):
        n = len(final_sites.get(enz, []))
        mark = "✓" if n else "✗"
        print(f"    {enz:10s}  {mark} ({n} occurrence(s))")

    unwanted = {e for e in final_sites if e not in desired_set}
    if unwanted:
        print(f"\n  Other sites still present (not in design):")
        for enz in sorted(unwanted):
            print(f"    {enz:10s}  {len(final_sites[enz])} occurrence(s)")

    print("\n[DONE] Plasmid construction complete.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
