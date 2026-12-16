import os
import sys
from unittest import TestCase

# coverage_report_single imports its sibling modules directly (i.e.
# `import load_data, utils`), so add athena/bin to the path
sys.path.append(
    os.path.abspath(os.path.join(os.path.realpath(__file__), "../../bin"))
)

import pandas as pd
from coverage_report_single import generateReport


class TestWriteSummary(TestCase):
    """
    Tests for generateReport.write_summary

    Checks the panel / test rows at the start of the clinical report
    summary (blue box), with and without panel_name
    """

    cov_summary = pd.DataFrame(
        {"gene": ["BRCA1"], "tx": ["NM_007294.4"], 20: [100.0]}
    )

    def get_summary(self, indication, panel_name, gms=False):
        return generateReport(20).write_summary(
            self.cov_summary, "100", "sample", None, indication, panel_name,
            gms
        )

    def get_rows(self, indication, panel_name, gms=False):
        """
        Return the rows before the gene list in the clinical report summary
        """
        summary = self.get_summary(indication, panel_name, gms)
        rows = summary.split('padding-top:10px">')[1].split("BRCA1")[0]

        return [row for row in rows.split("<br></br>") if row.strip()]

    def test_gms_panel_shows_test_and_versioned_panel(self):
        self.assertEqual(
            self.get_rows(
                "R208.1_Inherited breast cancer and ovarian cancer_P",
                "Inherited breast cancer and ovarian cancer_2.5"
            ),
            [
                "Test(s): R208.1 Inherited breast cancer and ovarian cancer",
                "Gene panel(s): Inherited breast cancer and ovarian cancer v2.5"
            ]
        )

    def test_single_genes_have_no_test_row(self):
        self.assertEqual(
            self.get_rows(
                "_HGNC:21698;_HGNC:22788", "_HGNC:21698;_HGNC:22788"
            ),
            ["Gene panel(s): HGNC:21698, HGNC:22788"]
        )

    def test_panel_name_html_escaped(self):
        self.assertEqual(
            self.get_rows(None, "Panel <A> & B_1.0"),
            ["Gene panel(s): Panel &lt;A&gt; &amp; B v1.0"]
        )

    def test_no_panel_name_unchanged_from_previous_release(self):
        """
        Without panel_name the cleaned indication is shown as Gene panel(s),
        as in releases before panel_name was added
        """
        self.assertEqual(
            self.get_rows(
                "R208.1_Inherited breast cancer and ovarian cancer_P;_HGNC:1234",
                None
            ),
            [
                "Gene panel(s): R208.1 Inherited breast cancer and ovarian "
                "cancer; HGNC:1234"
            ]
        )

    def test_no_panel_name_or_indication_has_no_rows(self):
        self.assertEqual(self.get_rows(None, None), [])

    def test_gms_labels_panel_as_gms_panel(self):
        self.assertEqual(
            self.get_rows(
                "R208.1_Inherited breast cancer and ovarian cancer_P",
                "Inherited breast cancer and ovarian cancer_2.5",
                gms=True
            ),
            [
                "Test(s): R208.1 Inherited breast cancer and ovarian cancer",
                "GMS panel(s): Inherited breast cancer and ovarian cancer v2.5"
            ]
        )

    def test_gms_without_panel_name_labels_indication_as_gms_panel(self):
        self.assertEqual(
            self.get_rows(
                "R208.1_Inherited breast cancer and ovarian cancer_P",
                None,
                gms=True
            ),
            [
                "GMS panel(s): R208.1 Inherited breast cancer and ovarian "
                "cancer"
            ]
        )

    def test_gms_leaves_coverage_sentence_unchanged(self):
        summary = self.get_summary(
            None, "PARP inhibitor (breast)_2.0", gms=True
        )
        self.assertIn("% of this panel was sequenced", summary)
        self.assertNotIn("Gene panel(s)", summary)
