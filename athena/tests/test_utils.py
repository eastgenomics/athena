import os
import sys
from unittest import TestCase


sys.path.append(os.path.abspath(
    os.path.join(os.path.realpath(__file__), '../../')
))

from bin import utils

class TestCleanIndication(TestCase):
    """
    Tests for utils.clean_indication

    Function takes in a string and improves formatting for displaying
    clinical indication in the report summary text through removing
    suffixes and underscore after the R code
    """

    def test_r_code_underscore_suffix_removed(self):
        """
        Test that if the indication string has an R code that the
        following underscore is removed
        """
        self.assertEqual(
            utils.clean_indication("R1.1_some_indication"),
            "R1.1 some_indication"
        )

    def test_suffix_removed(self):
        """
        Test that _G and _P suffixes get correctly removed
        """
        with self.subTest():
            self.assertEqual(
                utils.clean_indication("R1.1_some_indication_G"),
                "R1.1 some_indication"
            )

        with self.subTest():
            self.assertEqual(
                utils.clean_indication("R1.1_some_indication_P"),
                "R1.1 some_indication"
            )

    def test_hgnc_only_handled_correctly(self):
        """
        Test that HGNC IDs have underscore prefixes removed
        """
        self.assertEqual(
            utils.clean_indication("_HGNC:1234;_HGNC:5678"),
            "HGNC:1234; HGNC:5678"
        )

    def test_indication_and_gene_symbol(self):
        """
        Test that indication and gene symbols together handled correctly
        """
        with self.subTest():
            self.assertEqual(
                utils.clean_indication("R1.1_some_indication_G;_HGNC:1234"),
                "R1.1 some_indication; HGNC:1234"
            )


    def test_indication_not_changed(self):
        """
        Test that other indication string without what is being removed
        remain unchanged
        """
        self.assertEqual(
            utils.clean_indication("some_other_indication"),
            "some_other_indication"
        )


class TestParsePanelString(TestCase):
    """
    Tests for utils.parse_panel_string

    Splits the ';' separated panel string from eggd_dias_batch into
    panels (kept whole, with version) and HGNC IDs
    """

    def test_single_panel_kept_with_version(self):
        self.assertEqual(
            utils.parse_panel_string("PARP inhibitor (breast)_2.0"),
            (["PARP inhibitor (breast)_2.0"], [])
        )

    def test_single_genes(self):
        self.assertEqual(
            utils.parse_panel_string("_HGNC:21698;_HGNC:22788"),
            ([], ["HGNC:21698", "HGNC:22788"])
        )

    def test_genes_without_leading_underscore(self):
        self.assertEqual(
            utils.parse_panel_string("HGNC:21698; HGNC:22788"),
            ([], ["HGNC:21698", "HGNC:22788"])
        )

    def test_mixed_panels_and_genes_keep_order(self):
        self.assertEqual(
            utils.parse_panel_string("Panel A_1.0;_HGNC:1234;Panel B_2.1"),
            (["Panel A_1.0", "Panel B_2.1"], ["HGNC:1234"])
        )

    def test_unexpected_format_kept_whole(self):
        self.assertEqual(
            utils.parse_panel_string("Some panel v2"),
            (["Some panel v2"], [])
        )

    def test_empty_items_ignored(self):
        self.assertEqual(
            utils.parse_panel_string("Panel A_1.0;; "),
            (["Panel A_1.0"], [])
        )


class TestFormatPanelString(TestCase):
    """
    Tests for utils.format_panel_string

    Formats the panel string for display in the report summary and the
    clinical report summary (Gene panel(s)) section
    """

    def test_single_panel_version_shown_as_v(self):
        self.assertEqual(
            utils.format_panel_string(
                "Inherited breast cancer and ovarian cancer_2.5"
            ),
            "Inherited breast cancer and ovarian cancer v2.5"
        )

    def test_single_genes_comma_separated(self):
        self.assertEqual(
            utils.format_panel_string("_HGNC:21698;_HGNC:22788"),
            "HGNC:21698, HGNC:22788"
        )

    def test_panels_then_genes(self):
        self.assertEqual(
            utils.format_panel_string("Panel A_1.0;_HGNC:1234;Panel B_2.1"),
            "Panel A v1.0; Panel B v2.1; HGNC:1234"
        )

    def test_panel_name_containing_underscore_splits_on_last(self):
        self.assertEqual(
            utils.format_panel_string("Panel_with_underscores_3.12"),
            "Panel_with_underscores v3.12"
        )

    def test_panel_without_version_kept_whole(self):
        self.assertEqual(
            utils.format_panel_string("Some panel v2"),
            "Some panel v2"
        )


class TestGetTests(TestCase):
    """
    Tests for utils.get_tests

    Gets the test(s) (R code and name) from the ';' separated clinical
    indication string, skipping single genes
    """

    def test_single_test(self):
        self.assertEqual(
            utils.get_tests(
                "R208.1_Inherited breast cancer and ovarian cancer_P"
            ),
            ["R208.1 Inherited breast cancer and ovarian cancer"]
        )

    def test_single_genes_return_empty(self):
        self.assertEqual(utils.get_tests("_HGNC:21698;_HGNC:22788"), [])

    def test_multiple_tests_and_genes(self):
        self.assertEqual(
            utils.get_tests("R1.1_some_indication_G;_HGNC:1234;R22.3_other_P"),
            ["R1.1 some_indication", "R22.3 other"]
        )

    def test_unexpected_format_kept_cleaned(self):
        self.assertEqual(
            utils.get_tests("some_other_indication"),
            ["some_other_indication"]
        )
