#!/usr/bin/env python3
"""
Test suite for Universal Plasmid Maker.

Run:
    python -m pytest test_plasmid_maker.py -v
  or
    python test_plasmid_maker.py
"""

import os
import sys
import tempfile
import unittest

from plasmid_maker import (
    ENZYME_SITES,
    parse_fasta,
    write_fasta,
    parse_design,
    parse_markers_tab,
    lookup_marker,
    gc_skew,
    cumulative_gc_skew,
    find_dnaa_boxes,
    find_ori,
    find_all_restriction_sites,
    remove_restriction_site,
    modify_existing_plasmid,
    build_mcs,
    main,
)

DATA_DIR = os.path.dirname(os.path.abspath(__file__))
PUC19_FA = os.path.join(DATA_DIR, "pUC19.fa")
DESIGN_FILE = os.path.join(DATA_DIR, "Design_pUC19.txt")
MARKERS_TAB = os.path.join(DATA_DIR, "markers.tab")


# ─────────────────────────────────────────────────────────────────────────────
# FASTA I/O
# ─────────────────────────────────────────────────────────────────────────────
class TestFastaIO(unittest.TestCase):

    def test_parse_puc19_header(self):
        header, seq = parse_fasta(PUC19_FA)
        self.assertIn("pUC19", header)

    def test_parse_puc19_length(self):
        _, seq = parse_fasta(PUC19_FA)
        self.assertEqual(len(seq), 2686)

    def test_parse_puc19_starts_correctly(self):
        _, seq = parse_fasta(PUC19_FA)
        self.assertTrue(seq.startswith("GCGCCC"))

    def test_sequence_is_uppercase(self):
        _, seq = parse_fasta(PUC19_FA)
        self.assertEqual(seq, seq.upper())

    def test_nonexistent_file(self):
        with self.assertRaises(FileNotFoundError):
            parse_fasta("does_not_exist.fa")

    def test_roundtrip_write_read(self):
        fd, path = tempfile.mkstemp(suffix=".fa")
        os.close(fd)
        try:
            write_fasta(path, "test_header", "ACGTACGTACGT")
            header, seq = parse_fasta(path)
            self.assertEqual(header, "test_header")
            self.assertEqual(seq, "ACGTACGTACGT")
        finally:
            os.unlink(path)


# ─────────────────────────────────────────────────────────────────────────────
# Design file parser
# ─────────────────────────────────────────────────────────────────────────────
class TestDesignParser(unittest.TestCase):

    def test_restriction_site_count(self):
        sites, _ = parse_design(DESIGN_FILE)
        self.assertEqual(len(sites), 9)

    def test_ecori_absent_from_design(self):
        sites, _ = parse_design(DESIGN_FILE)
        self.assertNotIn("EcoRI", sites.values())

    def test_desired_enzymes_present(self):
        sites, _ = parse_design(DESIGN_FILE)
        expected = {"BamHI", "HindIII", "PstI", "SphI", "SalI",
                    "XbaI", "KpnI", "SacI", "SmaI"}
        self.assertEqual(set(sites.values()), expected)

    def test_markers_parsed(self):
        _, markers = parse_design(DESIGN_FILE)
        self.assertIn("AmpR_gene", markers)
        self.assertEqual(markers["AmpR_gene"], "Ampicillin")

    def test_all_marker_entries(self):
        _, markers = parse_design(DESIGN_FILE)
        self.assertEqual(len(markers), 3)


# ─────────────────────────────────────────────────────────────────────────────
# Markers tab parser
# ─────────────────────────────────────────────────────────────────────────────
class TestMarkersTab(unittest.TestCase):

    def test_load_count(self):
        db = parse_markers_tab(MARKERS_TAB)
        self.assertGreater(len(db), 5)

    def test_ecori_recognition(self):
        db = parse_markers_tab(MARKERS_TAB)
        self.assertIn("EcoRI", db)
        self.assertEqual(db["EcoRI"]["recognition"], "GAATTC")

    def test_lookup_ampicillin(self):
        db = parse_markers_tab(MARKERS_TAB)
        self.assertTrue(lookup_marker("Ampicillin", db))

    def test_lookup_missing_marker(self):
        db = parse_markers_tab(MARKERS_TAB)
        self.assertFalse(lookup_marker("Zeocin", db))


# ─────────────────────────────────────────────────────────────────────────────
# GC skew
# ─────────────────────────────────────────────────────────────────────────────
class TestGCSkew(unittest.TestCase):

    def test_pure_g_gives_positive_skew(self):
        skew = gc_skew("GGGGGGGGGG", window=5, step=1)
        for _, val in skew:
            self.assertAlmostEqual(val, 1.0)

    def test_pure_c_gives_negative_skew(self):
        skew = gc_skew("CCCCCCCCCC", window=5, step=1)
        for _, val in skew:
            self.assertAlmostEqual(val, -1.0)

    def test_balanced_gives_zero(self):
        skew = gc_skew("GCGCGCGCGC", window=10, step=1)
        for _, val in skew:
            self.assertAlmostEqual(val, 0.0, places=5)

    def test_cumulative_returns_values(self):
        _, seq = parse_fasta(PUC19_FA)
        cum = cumulative_gc_skew(seq)
        self.assertGreater(len(cum), 0)


# ─────────────────────────────────────────────────────────────────────────────
# DnaA box finder
# ─────────────────────────────────────────────────────────────────────────────
class TestDnaABoxFinder(unittest.TestCase):

    def test_exact_match(self):
        seq = "AAAA" + "TTATCCACA" + "AAAA"
        hits = find_dnaa_boxes(seq, max_mismatches=0)
        self.assertTrue(any(h[2] == 0 for h in hits))

    def test_with_mismatches(self):
        seq = "AAAA" + "TTGTCCACA" + "AAAA"
        hits = find_dnaa_boxes(seq, max_mismatches=1)
        self.assertTrue(len(hits) > 0)

    def test_no_hit_too_many_mismatches(self):
        seq = "AAAAAAAAAAAAAAA"
        hits = find_dnaa_boxes(seq, max_mismatches=0)
        self.assertEqual(len(hits), 0)


# ─────────────────────────────────────────────────────────────────────────────
# ORI finder
# ─────────────────────────────────────────────────────────────────────────────
class TestOriFinder(unittest.TestCase):

    def test_ori_within_bounds(self):
        _, seq = parse_fasta(PUC19_FA)
        start, end, _ = find_ori(seq)
        self.assertGreaterEqual(start, 0)
        self.assertLessEqual(end, len(seq))
        self.assertGreater(end - start, 50)

    def test_details_populated(self):
        _, seq = parse_fasta(PUC19_FA)
        _, _, details = find_ori(seq)
        self.assertIn("gc_skew_min_pos", details)
        self.assertIn("dnaa_box_count", details)
        self.assertIn("method", details)


# ─────────────────────────────────────────────────────────────────────────────
# Restriction site operations
# ─────────────────────────────────────────────────────────────────────────────
class TestRestrictionSites(unittest.TestCase):

    def test_ecori_found_in_puc19(self):
        _, seq = parse_fasta(PUC19_FA)
        sites = find_all_restriction_sites(seq)
        self.assertIn("EcoRI", sites)
        self.assertEqual(len(sites["EcoRI"]), 1)

    def test_bamhi_found_in_puc19(self):
        _, seq = parse_fasta(PUC19_FA)
        sites = find_all_restriction_sites(seq)
        self.assertIn("BamHI", sites)

    def test_all_mcs_sites_in_puc19(self):
        _, seq = parse_fasta(PUC19_FA)
        sites = find_all_restriction_sites(seq)
        for enz in ("BamHI", "HindIII", "PstI", "SphI", "SalI",
                     "XbaI", "KpnI", "SacI", "SmaI", "EcoRI"):
            self.assertIn(enz, sites, f"{enz} should be in pUC19")

    def test_remove_site_changes_base(self):
        seq = "AAAAAGAATTCAAAAA"
        mod = remove_restriction_site(seq, "EcoRI", "GAATTC", 5)
        self.assertNotIn("GAATTC", mod)
        self.assertEqual(len(mod), len(seq))

    def test_remove_site_preserves_length(self):
        seq = "TTTTTGGATCCTTTT"
        mod = remove_restriction_site(seq, "BamHI", "GGATCC", 5)
        self.assertEqual(len(mod), len(seq))
        self.assertNotIn("GGATCC", mod)


# ─────────────────────────────────────────────────────────────────────────────
# MCS builder
# ─────────────────────────────────────────────────────────────────────────────
class TestMCSBuilder(unittest.TestCase):

    def test_single_enzyme(self):
        mcs = build_mcs(["EcoRI"])
        self.assertEqual(mcs, "GAATTC")

    def test_multiple_enzymes(self):
        mcs = build_mcs(["EcoRI", "BamHI"], spacer="AAAA")
        self.assertIn("GAATTC", mcs)
        self.assertIn("GGATCC", mcs)
        self.assertIn("AAAA", mcs)

    def test_unknown_enzyme_skipped(self):
        mcs = build_mcs(["FakeEnzyme"])
        self.assertEqual(mcs, "")


# ─────────────────────────────────────────────────────────────────────────────
# Integration: pUC19 EcoRI removal
# ─────────────────────────────────────────────────────────────────────────────
class TestPUC19Integration(unittest.TestCase):
    """End-to-end test: modify pUC19 according to Design_pUC19.txt."""

    def setUp(self):
        _, self.seq = parse_fasta(PUC19_FA)
        self.sites, self.markers = parse_design(DESIGN_FILE)

    def test_ecori_present_in_original(self):
        self.assertIn("GAATTC", self.seq)

    def test_ecori_removed_in_output(self):
        modified = modify_existing_plasmid(self.seq, self.sites, self.markers)
        self.assertNotIn("GAATTC", modified)

    def test_output_length_unchanged(self):
        modified = modify_existing_plasmid(self.seq, self.sites, self.markers)
        self.assertEqual(len(modified), len(self.seq))

    def test_desired_sites_preserved(self):
        modified = modify_existing_plasmid(self.seq, self.sites, self.markers)
        for enz_name in self.sites.values():
            site_seq = ENZYME_SITES[enz_name]
            self.assertIn(site_seq, modified,
                          f"{enz_name} ({site_seq}) must remain in output")

    def test_cli_produces_output_file(self):
        fd, outpath = tempfile.mkstemp(suffix=".fa")
        os.close(fd)
        try:
            rc = main(["-i", PUC19_FA,
                       "-d", DESIGN_FILE,
                       "-m", MARKERS_TAB,
                       "-o", outpath])
            self.assertEqual(rc, 0)
            self.assertTrue(os.path.exists(outpath))
            header, out_seq = parse_fasta(outpath)
            self.assertNotIn("GAATTC", out_seq)
            self.assertEqual(len(out_seq), 2686)
        finally:
            os.unlink(outpath)


if __name__ == "__main__":
    unittest.main()
