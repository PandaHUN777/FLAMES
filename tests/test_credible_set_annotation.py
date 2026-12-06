import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from annotate import full_annotation_of_credset


class CredibleSetAnnotationTests(unittest.TestCase):
    def annotate_set(self, text, snp_col, prob_col, c95=False):
        with tempfile.TemporaryDirectory() as workdir:
            path = Path(workdir) / "locus.cred"
            path.write_text(text, encoding="utf-8")
            genes = pd.DataFrame(
                {"ensg": ["synthetic"], "symbol": ["SYN"], "distance": [0]}
            )

            # Stop at the external reference-data boundaries. The production
            # input parsing, locus metadata, and CSV output run unchanged.
            with ExitStack() as stack:
                stack.enter_context(
                    patch("annotate.Genes_in_locus_bp_based", return_value=genes)
                )
                annotate = stack.enter_context(
                    patch("annotate.annotate_credset", return_value=genes)
                )
                stack.enter_context(
                    patch("annotate.POPS_MAGMA_annotation", side_effect=lambda df, *_: df)
                )
                stack.enter_context(
                    patch("annotate.create_relative_annotation", side_effect=lambda df: df)
                )
                result = full_annotation_of_credset(
                    (str(path), 1, None),
                    "GRCH37",
                    False,
                    workdir,
                    workdir,
                    None,
                    None,
                    None,
                    str(Path(workdir) / "no_gene_override"),
                    SNP_col=snp_col,
                    prob_col=prob_col,
                    c95=c95,
                )

            self.assertEqual(result, (True, ""))
            selected = annotate.call_args.args[1]
            output = pd.read_csv(
                Path(workdir) / "FLAMES_annotated_locus.cred", sep="\t"
            )
            return list(selected[snp_col]), output.loc[0, "credset_size"]

    def test_padding_in_other_set_does_not_drop_selected_variants(self):
        finemap = (
            "cred1 prob1 cred2 prob2\n"
            "1:100:A:C 0.5 1:500:G:T 0.6\n"
            "1:200:G:C 0.3 NA NA\n"
            "1:300:T:A 0.2 NA NA\n"
            "1:400:T:C NA 1:600:C:G 0.4\n"
            "NA 0.1 NA NA\n"
        )
        with self.subTest(set=1):
            self.assertEqual(
                self.annotate_set(finemap, "cred1", "prob1"),
                (["1:100:A:C", "1:200:G:C", "1:300:T:A"], 3),
            )
        with self.subTest(set=2):
            self.assertEqual(
                self.annotate_set(finemap, "cred2", "prob2"),
                (["1:500:G:T", "1:600:C:G"], 2),
            )

    def test_two_column_95_percent_set_still_filters_by_probability(self):
        single = (
            "variant pip\n"
            "1:100:A:C 0.80\n"
            "1:200:G:C 0.17\n"
            "1:300:T:A 0.03\n"
        )
        self.assertEqual(
            self.annotate_set(single, "variant", "pip", c95=True),
            (["1:200:G:C", "1:100:A:C"], 2),
        )


if __name__ == "__main__":
    unittest.main()
