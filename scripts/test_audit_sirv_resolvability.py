"""Synthetic coordinate-only examples; none of these rows are provider data."""

import csv
import io
import tempfile
import unittest
from pathlib import Path

from scripts.audit_sirv_resolvability import load_reference, parse_exons, render_tsv


def exon(tid, start, end, strand="-", seqid="SIRV1", gene="SIRV1"):
    return (
        f'{seqid}\tsynthetic\texon\t{start}\t{end}\t.\t{strand}\t.\t'
        f'gene_id "{gene}"; transcript_id "{tid}";'
    )


def fixture_rows():
    # 102 shares one exact junction and overlaps only part of the longer exon.
    # 108 mirrors the other junction; the off-locus model is never compatible.
    return [
        exon("SIRV101", 1, 5), exon("SIRV101", 11, 20),
        exon("SIRV103", 1, 5), exon("SIRV103", 13, 21),
        exon("SIRV102", 1, 5, gene="overlapping_gene"),
        exon("SIRV102", 11, 18, gene="overlapping_gene"),
        exon("SIRV108", 1, 5, strand="+"), exon("SIRV108", 13, 19, strand="+"),
        exon("SIRV201", 1, 5, seqid="SIRV2"), exon("SIRV201", 13, 21, seqid="SIRV2"),
    ]


def result_rows():
    models = parse_exons("\n".join(fixture_rows()))
    table = csv.DictReader(io.StringIO(render_tsv("synthetic", models)), delimiter="\t")
    return {
        (row["feature"], int(row["start_1based_inclusive"]), int(row["end_1based_inclusive"])): row
        for row in table
    }


class SirvResolvabilityTests(unittest.TestCase):
    def test_exon_blocks_split_at_all_competitor_boundaries(self):
        rows = result_rows()
        self.assertEqual(rows["exon_block", 1, 5]["same_strand_models"], "SIRV101,SIRV102,SIRV103")
        partial = rows["exon_block", 19, 19]
        self.assertEqual(partial["same_strand_models"], "SIRV101,SIRV103")
        self.assertEqual(partial["opposite_strand_models"], "SIRV108")
        self.assertEqual(partial["donor_exon_base_1based"], "")
        terminal = rows["exon_block", 21, 21]
        self.assertEqual(terminal["same_strand_models"], "SIRV103")
        self.assertEqual(terminal["opposite_strand_models"], "")
        self.assertEqual(terminal["without_strand"], "unique")

    def test_exact_junctions_preserve_reverse_orientation_and_strand_ambiguity(self):
        rows = result_rows()
        shared = rows["junction", 6, 10]
        self.assertEqual(shared["target_models"], "SIRV101")
        self.assertEqual(shared["same_strand_models"], "SIRV101,SIRV102")
        self.assertEqual(shared["with_strand"], "shared")
        mirror = rows["junction", 6, 12]
        self.assertEqual(mirror["donor_exon_base_1based"], "13")
        self.assertEqual(mirror["acceptor_exon_base_1based"], "5")
        self.assertEqual(mirror["same_strand_models"], "SIRV103")
        self.assertEqual(mirror["opposite_strand_models"], "SIRV108")
        self.assertEqual(mirror["with_strand"], "unique")
        self.assertEqual(mirror["without_strand"], "shared")

    def test_row_order_and_parsed_line_endings_do_not_change_projection(self):
        rows = fixture_rows()
        original = render_tsv("synthetic", parse_exons("\n".join(rows)))
        reordered = render_tsv("synthetic", parse_exons("\r\n".join(reversed(rows))))
        self.assertEqual(original, reordered)
        self.assertNotIn("\r", original)

    def test_refuses_conflicting_identity_invalid_geometry_and_missing_target(self):
        with self.assertRaisesRegex(ValueError, "conflicting identity"):
            parse_exons("\n".join([exon("SIRV101", 1, 5), exon("SIRV101", 11, 20, strand="+")]))
        with self.assertRaisesRegex(ValueError, "touching exons"):
            parse_exons("\n".join([exon("SIRV101", 1, 5), exon("SIRV101", 6, 9)]))
        with self.assertRaisesRegex(ValueError, "both pilot targets"):
            render_tsv("synthetic", parse_exons(exon("SIRV101", 1, 5)))

    def test_unpinned_reference_is_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "synthetic.gtf"
            path.write_bytes("\n".join(fixture_rows()).encode("ascii"))
            with self.assertRaisesRegex(ValueError, "SHA-256 does not match"):
                load_reference(path, "lexogen-set4-20210507")


if __name__ == "__main__":
    unittest.main()
