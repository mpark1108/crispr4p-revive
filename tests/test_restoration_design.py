import json
import tempfile
import unittest
from dataclasses import replace
from io import BytesIO
from pathlib import Path
from unittest.mock import Mock, patch

import webapp
from crispr4p.disruption import load_cassettes
from crispr4p.primers import (
    InsertionPrimerPair,
    PrimerNotFoundError,
    insertion_primers,
    outer_primers,
)
from crispr4p.resources import read_fasta
from crispr4p.restoration import build_donor, pcr_donor
from crispr4p.service import Crispr4pService
from crispr4p.spedit import reverse_complement


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FASTA = DATA / "Schizosaccharomyces_pombe.ASM294v2.26.dna.toplevel.fa"


class RestorationDesignTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = read_fasta(FASTA)["III"].sequence
        cls.cassettes = load_cassettes(DATA / "stop_cassettes.json")
        cache = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cache.cleanup)
        cls.service = Crispr4pService.from_project_data(precomputed_folder=cache.name)

    def test_restoration_donor(self):
        cut = (1316791, 1316792)
        donor = build_donor(self.reference, cut, 80)

        self.assertEqual(self.reference[1316711:1316791], donor.left_arm)
        self.assertEqual(self.reference[1316791:1316871], donor.right_arm)
        self.assertEqual(self.reference[1316711:1316871], donor.sequence)
        self.assertEqual(reverse_complement(donor.sequence), donor.reverse)
        self.assertEqual(160, donor.total_length)

        oligos = donor.oligos
        self.assertEqual(donor.left_arm + donor.right_arm[:20], oligos.forward)
        self.assertEqual(
            reverse_complement(donor.left_arm[-20:] + donor.right_arm),
            oligos.reverse,
        )
        self.assertEqual(
            donor.left_arm[-20:] + donor.right_arm[:20],
            oligos.overlap,
        )
        self.assertEqual(
            reverse_complement(oligos.overlap),
            oligos.reverse[-len(oligos.overlap):],
        )
        self.assertEqual(
            (100, 100, 40),
            (
                len(oligos.forward),
                len(oligos.reverse),
                len(oligos.overlap),
            ),
        )
        self.assertEqual(donor.sequence, oligos.product)
        self.assertEqual(160, oligos.product_length)

        edited = donor.left_arm + self.cassettes[0].sequence + donor.right_arm
        self.assertEqual(donor.sequence, edited[:80] + edited[103:])
        self.assertIn("ACATTGGCTTACGACGGTCGTGG", donor.sequence)
        self.assertNotIn(self.cassettes[0].sequence, donor.sequence)

        with self.assertRaisesRegex(ValueError, "adjacent bases"):
            build_donor(self.reference, (100, 102), 80)
        with self.assertRaisesRegex(ValueError, "positive integer"):
            build_donor(self.reference, cut, 0)
        with self.assertRaisesRegex(ValueError, "complete homology arms"):
            build_donor(self.reference, (40, 41), 80)

    def test_service_builds_aligned_donors(self):
        service = self.service
        result = service.design_gene("ade6")
        annotations = service.annotate_guides(result.guides)
        donors = service.restoration_donors(
            result.guides,
            annotations,
            80,
            result.name,
        )

        self.assertEqual(len(result.guides), len(donors))
        self.assertEqual(
            self.reference[
                result.guides[0].cut_coordinates[0] - 80:
                result.guides[0].cut_coordinates[0] + 80
            ],
            donors[0].sequence,
        )

        bub1 = service.design_gene("bub1")
        bub1_annotations = service.annotate_guides(bub1.guides)
        bub1_donor = service.restoration_donors(
            bub1.guides,
            bub1_annotations,
            80,
            bub1.name,
        )[0]
        bub1_cut = bub1.guides[0].cut_coordinates[0]
        self.assertEqual(
            self.reference[bub1_cut - 80:bub1_cut + 80],
            bub1_donor.sequence,
        )

        noncoding = service.design_gene("SPNCRNA.1438")
        noncoding_annotations = service.annotate_guides(noncoding.guides)
        self.assertTrue(
            all(
                donor is None
                for donor in service.restoration_donors(
                    noncoding.guides,
                    noncoding_annotations,
                    80,
                    noncoding.name,
                )
            )
        )

        with self.assertRaisesRegex(ValueError, "counts must match"):
            service.restoration_donors(result.guides, (), 80, result.name)

    def test_pcr_donor_bounds(self):
        reference = self.reference[1316691:1316991]
        pair = InsertionPrimerPair(
            forward=reference[10:30],
            reverse=reverse_complement(reference[170:190]),
            forward_tm=60,
            reverse_tm=60,
            wt_product_size=180,
            insert_length=23,
            forward_start=10,
            reverse_end=189,
        )
        # The 300-bp search window is clipped at the chromosome start.
        donor = pcr_donor(reference, (100, 101), pair)
        self.assertEqual((10, 190), (donor.start, donor.end))
        self.assertEqual(reference[10:100], donor.left_arm)
        self.assertEqual(reference[100:190], donor.right_arm)
        self.assertEqual(180, donor.total_length)
        self.assertEqual(reverse_complement(reference[10:190]), donor.reverse)

        for bad_pair, message in (
            (replace(pair, forward_start=None), "positions"),
            (replace(pair, wt_product_size=181), "length"),
            (replace(pair, forward=reverse_complement(pair.forward)), "sequences"),
            (replace(pair, forward_start=30), "homology arms"),
        ):
            with self.subTest(message=message):
                with self.assertRaisesRegex(ValueError, message):
                    pcr_donor(reference, (100, 101), bad_pair)
        with self.assertRaisesRegex(ValueError, "adjacent"):
            pcr_donor(reference, (100, 102), pair)
        with self.assertRaises(PrimerNotFoundError):
            outer_primers(reference, donor.start, donor.end)

    def test_pcr_options(self):
        service = self.service
        cases = (
            ((1316791, 1316792), "ACATTGGCTTACGACGGTCG", "+"),
            ((1314931, 1314932), "TATCAGATTGCTCGGCCACA", "-"),
            ((1317806, 1317807), "GTGGCGACAGGGACACCTCG", "+"),
        )
        for cut, guide, strand in cases:
            with self.subTest(guide=guide, strand=strand), patch(
                "crispr4p.service.design_insertion_primers", wraps=insertion_primers
            ) as donor_search, patch(
                "crispr4p.service.outer_primers", wraps=outer_primers
            ) as check_search:
                options = service.cassette_options("III", cut, guide, 1, strand)
                donor_search.assert_called_once()
                check_search.assert_called_once()
                for option in options:
                    donor, pair, check = (
                        option.restoration, option.spanning, option.validation
                    )
                    self.assertIsNotNone(check)
                    self.assertIs(donor, options[0].restoration)
                    start = max(0, cut[0] - 300) + pair.forward_start
                    end = max(0, cut[0] - 300) + pair.reverse_end + 1
                    self.assertEqual((start, end), (donor.start, donor.end))
                    self.assertEqual(self.reference[start:end], donor.sequence)
                    self.assertEqual(self.reference[start:cut[0]], donor.left_arm)
                    self.assertEqual(self.reference[cut[0]:end], donor.right_arm)
                    self.assertGreaterEqual(len(donor.left_arm), 80)
                    self.assertGreaterEqual(len(donor.right_arm), 80)
                    self.assertEqual(pair.wt_product_size, donor.total_length)
                    self.assertTrue(donor.sequence.startswith(pair.forward))
                    self.assertTrue(donor.sequence.endswith(
                        reverse_complement(pair.reverse)
                    ))

                    outer_start = max(0, donor.start - 300) + check.forward_start
                    outer_end = max(0, donor.start - 300) + check.reverse_end + 1
                    self.assertLessEqual(
                        outer_start + len(check.forward), donor.start
                    )
                    self.assertGreaterEqual(
                        outer_end - len(check.reverse), donor.end
                    )
                    product = self.reference[outer_start:outer_end]
                    self.assertEqual(check.wt_product_size, len(product))
                    self.assertTrue(product.startswith(check.forward))
                    self.assertTrue(product.endswith(
                        reverse_complement(check.reverse)
                    ))
                    self.assertEqual(
                        len(product) + len(option.insert),
                        check.disrupted_product_size,
                    )
                    for tm in (check.forward_tm, check.reverse_tm):
                        self.assertTrue(57 <= tm <= 63)

        donor = service.cassette_options(
            "III", cases[0][0], cases[0][1], 1, "+"
        )[0].restoration
        self.assertEqual((298, 170, 128), (
            donor.total_length, len(donor.left_arm), len(donor.right_arm)
        ))

    def test_outer_search_limits(self):
        designer = Mock(return_value={"PRIMER_PAIR_NUM_RETURNED": 0})
        with self.assertRaises(PrimerNotFoundError):
            outer_primers(
                self.reference, 1316621, 1316919, primer_designer=designer
            )
        ranges = []
        for call in designer.call_args_list:
            sequence, settings = call.args
            self.assertEqual([[300, 298]], sequence["SEQUENCE_EXCLUDED_REGION"])
            self.assertEqual(
                [[0, 300, 598, 300]],
                sequence["SEQUENCE_PRIMER_PAIR_OK_REGION_LIST"],
            )
            ranges.append(settings["PRIMER_PRODUCT_SIZE_RANGE"][0])
            self.assertEqual(
                (57, 63), (settings["PRIMER_MIN_TM"], settings["PRIMER_MAX_TM"])
            )
        self.assertEqual([[334, 498], [499, 698], [699, 898]], ranges)

    def test_missing_pairs(self):
        service = self.service
        args = ("III", (1316791, 1316792), "ACATTGGCTTACGACGGTCG", 1, "+")
        with patch("crispr4p.service.outer_primers", side_effect=PrimerNotFoundError):
            options = service.cassette_options(*args)
        self.assertTrue(options[0].available)
        for option in options:
            self.assertIsNotNone(option.restoration)
            self.assertIsNotNone(option.spanning)
            self.assertIsNone(option.validation)

        with patch(
            "crispr4p.service.design_insertion_primers", side_effect=PrimerNotFoundError
        ), patch("crispr4p.service.outer_primers") as check_search:
            options = service.cassette_options(*args)
        check_search.assert_not_called()
        self.assertTrue(options[0].available)
        self.assertFalse(any(option.available for option in options[1:]))
        for option in options:
            self.assertIsNone(option.restoration)
            self.assertIsNone(option.validation)

    def test_pcr_payload(self):
        service = self.service
        handler = webapp.WebHandler()
        handler.send_response = Mock()
        handler.send_header = Mock()
        handler.end_headers = Mock()
        handler.wfile = BytesIO()
        with patch.object(webapp, "create_service", return_value=service):
            handler.serve_cassette_options({
                "chromosome": ["III"], "cut_left": ["1316791"],
                "cut_right": ["1316792"], "guide": ["ACATTGGCTTACGACGGTCG"],
                "cassette_id": ["1"], "coding_strand": ["+"],
            })
        formats = json.loads(handler.wfile.getvalue())["formats"]
        for item in formats:
            donor = item["restoration"]
            pair = item["primers"]
            check = item["validation"]
            self.assertEqual(self.reference[1316621:1316919], donor["sequence"])
            self.assertEqual(
                donor["left_arm"] + donor["right_arm"], donor["sequence"]
            )
            self.assertEqual(reverse_complement(donor["sequence"]), donor["reverse"])
            self.assertEqual(pair["wt_product_size"], donor["total_length"])
            self.assertNotEqual(pair["forward"], check["forward"])
            self.assertGreater(check["wt_product_size"], donor["total_length"])
            self.assertEqual(
                check["wt_product_size"] + item["length"],
                check["disrupted_product_size"],
            )


if __name__ == "__main__":
    unittest.main()
