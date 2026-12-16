import os
import pathlib
import sys
from unittest import TestCase

sys.path.append(os.path.abspath(os.path.join(os.path.realpath(__file__), "../../")))

import pandas as pd
import pandas.testing as pd_testing
from bin.load_data import loadData


class TestGetPanelName(TestCase):
    """
    Tests for loadData.get_panel_name

    Function returns the HTML list item displaying the panel(s) / gene(s)
    in the report summary, from either the given panel_name string or
    the panel bed file name
    """

    prefix = "<li>Panel(s) / gene(s) included in report: "

    def test_name_derived_from_single_panel_bed(self):
        """
        Test that with no panel_name the name is derived from the bed file
        """
        self.assertEqual(
            loadData.get_panel_name("R208.1_b38.bed"),
            f"{self.prefix}<b>R208.1</b></li>"
        )

    def test_name_derived_from_multi_panel_bed(self):
        """
        Test that multiple panels / genes in the bed file name joined
        with && are each displayed
        """
        self.assertEqual(
            loadData.get_panel_name("_HGNC:21698&&_HGNC:22788_b38.bed"),
            f"{self.prefix}<b>HGNC:21698,&nbspHGNC:22788</b></li>"
        )

    def test_single_gms_panel(self):
        """
        Test that a GMS panel test shows the test and panel name with version
        """
        self.assertEqual(
            loadData.get_panel_name(
                "R208.1_b38.bed",
                "Inherited breast cancer and ovarian cancer_2.5",
                "R208.1_Inherited breast cancer and ovarian cancer_P"
            ),
            "<li>Test(s): <b>R208.1 Inherited breast cancer and ovarian cancer</b></li>\n"
            f"{self.prefix}<b>Inherited breast cancer and ovarian cancer v2.5</b></li>"
        )

    def test_multiple_single_genes(self):
        """
        Test that single gene tests have no test(s) line, and show comma
        separated HGNC IDs
        """
        self.assertEqual(
            loadData.get_panel_name(
                "_HGNC:21698&&_HGNC:22788_b38.bed",
                "_HGNC:21698;_HGNC:22788",
                "_HGNC:21698;_HGNC:22788"
            ),
            f"{self.prefix}<b>HGNC:21698, HGNC:22788</b></li>"
        )

    def test_multiple_panels_and_genes(self):
        """
        Test that multiple panels and genes in one report are listed in order
        """
        self.assertEqual(
            loadData.get_panel_name(
                None,
                "Panel A_3.0;Panel B_4.2;_HGNC:1234",
                "R1.1_Panel A_P;R2.1_Panel B_G;_HGNC:1234"
            ),
            "<li>Test(s): <b>R1.1 Panel A; R2.1 Panel B</b></li>\n"
            f"{self.prefix}<b>Panel A v3.0; Panel B v4.2; HGNC:1234</b></li>"
        )

    def test_no_indication_omits_tests_line(self):
        """
        Test that the test(s) line is omitted if no indication is given
        """
        self.assertEqual(
            loadData.get_panel_name(None, "PARP inhibitor (breast)_2.0"),
            f"{self.prefix}<b>PARP inhibitor (breast) v2.0</b></li>"
        )

    def test_unparseable_panel_name_shown_whole(self):
        """
        Test that a panel without a version suffix is shown whole
        """
        self.assertEqual(
            loadData.get_panel_name(None, "Some panel v2", "R1.1_Some panel_P"),
            "<li>Test(s): <b>R1.1 Some panel</b></li>\n"
            f"{self.prefix}<b>Some panel v2</b></li>"
        )

    def test_panel_name_html_escaped(self):
        """
        Test that HTML special characters in panel_name are escaped
        """
        self.assertEqual(
            loadData.get_panel_name(None, "Panel <A> & B_1.0"),
            f"{self.prefix}<b>Panel &lt;A&gt; &amp; B v1.0</b></li>"
        )

    def test_whitespace_panel_name_falls_back_to_bed(self):
        """
        Test that an empty / whitespace only panel_name is ignored
        """
        self.assertEqual(
            loadData.get_panel_name("R208.1_b38.bed", "  "),
            f"{self.prefix}<b>R208.1</b></li>"
        )

    def test_no_panel_or_panel_name_returns_empty_string(self):
        """
        Test that nothing is displayed if neither are given
        """
        self.assertEqual(loadData.get_panel_name(None, None), "")

    def test_gms_labels_panel_name_as_gms_panel(self):
        """
        Test that with gms the panel line is labelled GMS panel(s) and the
        test(s) line is unchanged
        """
        self.assertEqual(
            loadData.get_panel_name(
                None,
                "PARP inhibitor (breast)_2.0",
                "R444.1_PARP inhibitor (breast)_P",
                gms=True
            ),
            "<li>Test(s): <b>R444.1 PARP inhibitor (breast)</b></li>\n"
            "<li>GMS panel(s) / gene(s) included in report: "
            "<b>PARP inhibitor (breast) v2.0</b></li>"
        )

    def test_gms_labels_bed_derived_name_as_gms_panel(self):
        """
        Test that with gms the name derived from the bed file is labelled
        GMS panel(s)
        """
        self.assertEqual(
            loadData.get_panel_name("R208.1_b38.bed", gms=True),
            "<li>GMS panel(s) / gene(s) included in report: "
            "<b>R208.1</b></li>"
        )


class TestLoadDataFile(TestCase):
    """
    Tests for utils.load_data_file
    """

    def test_file_not_found_raises_exception(self):
        """
        Test that a FileNotFoundError is raised if the file does not exist
        """
        loader = loadData()
        with self.assertRaises(FileNotFoundError):
            loader.read_panel_bed("non_existent_file.txt")

    def test_loading_bed_with_header(self):
        """
        Test that a BED file with a header is loaded correctly
        """
        test_file_path = pathlib.Path("athena/tests/test_data/example_bed.bed")

        columns = ["chrom", "start", "end", "transcript"]

        expected_df = pd.DataFrame(
            [
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
            ],
            columns=columns,
        ).astype({"chrom": str, "start": "Int64", "end": "Int64", "transcript": str})

        loader = loadData()
        loaded_df = loader.read_panel_bed(test_file_path)

        pd_testing.assert_frame_equal(loaded_df, expected_df)

    def test_loading_bed_with_no_header(self):
        """
        Test that a BED file with no header is loaded correctly
        """
        test_file_path = pathlib.Path(
            "athena/tests/test_data/example_bed_no_header.bed"
        )

        columns = ["chrom", "start", "end", "transcript"]

        expected_df = pd.DataFrame(
            [
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
            ],
            columns=columns,
        ).astype({"chrom": str, "start": "Int64", "end": "Int64", "transcript": str})

        loader = loadData()
        loaded_df = loader.read_panel_bed(test_file_path)

        pd_testing.assert_frame_equal(loaded_df, expected_df)

    def test_loading_bed_with_chr_prefix(self):
        """
        Test that a BED file with 'chr' prefix in chromosome names is loaded
        correctly and 'chr' prefix is removed
        """
        test_file_path = pathlib.Path(
            "athena/tests/test_data/example_bed_chr_prefix.bed"
        )

        columns = ["chrom", "start", "end", "transcript"]
        expected_df = pd.DataFrame(
            [
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["1", 17345376, 17345453, "NM_003000.2"],
            ],
            columns=columns,
        ).astype({"chrom": str, "start": "Int64", "end": "Int64", "transcript": str})
        loader = loadData()
        loaded_df = loader.read_panel_bed(test_file_path)
        pd_testing.assert_frame_equal(loaded_df, expected_df)

    def test_loading_empty_bed_file(self):
        """
        Test that an empty BED file is loaded correctly as an empty DataFrame
        """
        test_file_path = pathlib.Path("athena/tests/test_data/example_bed_empty.bed")
        columns = ["chrom", "start", "end", "transcript"]
        expected_df = pd.DataFrame(columns=columns).astype(
            {"chrom": str, "start": "Int64", "end": "Int64", "transcript": str}
        )
        loader = loadData()
        loaded_df = loader.read_panel_bed(test_file_path)
        pd_testing.assert_frame_equal(loaded_df, expected_df)

    def test_loading_bed_with_mixed_chr_prefix(self):
        """
        Test that a BED file with mixed 'chr' prefix (some with, some without)
        has all 'chr' prefixes removed
        """
        test_file_path = pathlib.Path(
            "athena/tests/test_data/example_bed_mixed_chr.bed"
        )
        columns = ["chrom", "start", "end", "transcript"]
        expected_df = pd.DataFrame(
            [
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["2", 17345376, 17345453, "NM_003001.2"],
                ["X", 17345376, 17345453, "NM_003002.2"],
                ["Y", 17345376, 17345453, "NM_003003.2"],
            ],
            columns=columns,
        ).astype({"chrom": str, "start": "Int64", "end": "Int64", "transcript": str})
        loader = loadData()
        loaded_df = loader.read_panel_bed(test_file_path)
        pd_testing.assert_frame_equal(loaded_df, expected_df)

    def test_loading_bed_with_different_chromosomes(self):
        """
        Test that a BED file with different chromosome types (numeric, X, Y, MT)
        is loaded correctly
        """
        test_file_path = pathlib.Path(
            "athena/tests/test_data/example_bed_diff_chroms.bed"
        )
        columns = ["chrom", "start", "end", "transcript"]
        expected_df = pd.DataFrame(
            [
                ["1", 17345376, 17345453, "NM_003000.2"],
                ["10", 17345376, 17345453, "NM_003001.2"],
                ["X", 17345376, 17345453, "NM_003002.2"],
                ["Y", 17345376, 17345453, "NM_003003.2"],
                ["MT", 17345376, 17345453, "NM_003004.2"],
            ],
            columns=columns,
        ).astype({"chrom": str, "start": "Int64", "end": "Int64", "transcript": str})
        loader = loadData()
        loaded_df = loader.read_panel_bed(test_file_path)
        pd_testing.assert_frame_equal(loaded_df, expected_df)

    def test_loading_bed_dtype_preservation(self):
        """
        Test that data types are correctly preserved when loading BED file
        """
        test_file_path = pathlib.Path("athena/tests/test_data/example_bed.bed")
        loader = loadData()
        loaded_df = loader.read_panel_bed(test_file_path)
        assert loaded_df["chrom"].dtype == "object"  # str
        assert loaded_df["start"].dtype == "Int64"
        assert loaded_df["end"].dtype == "Int64"
        assert loaded_df["transcript"].dtype == "object"  # str

    def test_loading_bed_with_single_row(self):
        """
        Test that a BED file with a single row is loaded correctly
        """
        test_file_path = pathlib.Path(
            "athena/tests/test_data/example_bed_single_row.bed"
        )
        columns = ["chrom", "start", "end", "transcript"]
        expected_df = pd.DataFrame(
            [["1", 17345376, 17345453, "NM_003000.2"]], columns=columns
        ).astype({"chrom": str, "start": "Int64", "end": "Int64", "transcript": str})
        loader = loadData()
        loaded_df = loader.read_panel_bed(test_file_path)
        pd_testing.assert_frame_equal(loaded_df, expected_df)
