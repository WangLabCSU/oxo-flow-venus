#!/usr/bin/env python3
"""Offline tests for clinical_oncokb (pure helpers, no network, stdlib only).

Covers:
  * resolve_tumor_type — explicit OncoTree code wins; cohort label mapped
    (colorectal -> COADREAD, gastric_gej -> STAD); unknown -> pan-cancer "";
  * clean_alt / _three_to_one — 3-letter -> 1-letter, p. prefix stripping,
    percent-decoded '=', stop/stainless rejection;
  * annotate_rows — only protein-altering rows queried, tumorType attached
    only when scoped;
  * extract_fields — mutationEffect.knownEffect (not oncogenic) lands in
    oncokb_mutation_effect; oncogenic in oncokb_oncogenic; levels joined by
    ';'; treatments deduped.

Run: python3 tests/test_clinical_oncokb.py
"""
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import clinical_oncokb as co  # noqa: E402


class TumorType(unittest.TestCase):
    def test_cohort_mapping(self):
        self.assertEqual(co.resolve_tumor_type("", "colorectal"), "COADREAD")
        self.assertEqual(co.resolve_tumor_type("", "gastric_gej"), "STAD")

    def test_explicit_wins(self):
        self.assertEqual(co.resolve_tumor_type("LUAD", "colorectal"), "LUAD")

    def test_unknown_is_pancancer(self):
        self.assertEqual(co.resolve_tumor_type("", "something_else"), "")
        self.assertEqual(co.resolve_tumor_type("", ""), "")


class Alteration(unittest.TestCase):
    def test_three_to_one(self):
        self.assertEqual(co.clean_alt("p.Val600Glu"), "V600E")
        self.assertEqual(co.clean_alt("E542K"), "E542K")

    def test_synonymous_dropped(self):
        self.assertEqual(co.clean_alt("Ala198%3D"), "")
        self.assertEqual(co.clean_alt("p.Arg100Ter"), "")

    def test_ins_not_scored(self):
        self.assertEqual(co.clean_alt("Leu378_Asp379insGlu"), "")


class Queries(unittest.TestCase):
    def test_scope_attached_only_when_set(self):
        rows = [{"gene": "PIK3CA", "hgvsp": "Glu542Lys"},
                {"gene": "TP53", "hgvsp": ""}]
        q, idx = co.annotate_rows(rows, "COADREAD", "GRCh38")
        self.assertEqual(idx, [0])
        self.assertEqual(q[0]["tumorType"], "COADREAD")
        self.assertEqual(q[0]["alteration"], "E542K")
        q2, _ = co.annotate_rows(rows, "", "GRCh38")
        self.assertNotIn("tumorType", q2[0])


class ResponseFields(unittest.TestCase):
    def test_extract(self):
        res = {
            "oncogenic": "Oncogenic",
            "mutationEffect": {"knownEffect": "Gain-of-function"},
            "highestSensitiveLevel": "LEVEL_3B",
            "highestResistanceLevel": "LEVEL_R1",
            "highestFdaLevel": "LEVEL_Fda3",
            "dataVersion": "v7.8",
            "treatments": [
                {"level": "LEVEL_3B",
                 "drugs": [{"drugName": "Alpelisib"},
                           {"drugName": "Fulvestrant"}]},
                {"level": "LEVEL_3B",
                 "drugs": [{"drugName": "Alpelisib"},
                           {"drugName": "Fulvestrant"}]},
            ],
        }
        f = co.extract_fields(res, "COADREAD")
        self.assertEqual(f["oncokb_level"], "LEVEL_3B;LEVEL_R1")
        self.assertEqual(f["oncokb_mutation_effect"], "Gain-of-function")
        self.assertEqual(f["oncokb_oncogenic"], "Oncogenic")
        self.assertEqual(f["oncokb_fda_level"], "LEVEL_Fda3")
        self.assertEqual(f["oncokb_data_version"], "v7.8")
        self.assertEqual(f["oncokb_treatment"],
                         "Alpelisib;Fulvestrant[LEVEL_3B]")


if __name__ == "__main__":
    unittest.main()
