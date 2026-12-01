import json
import re
import unittest

from gtdb_hgt.report_table import INHERITANCE_LABELS, filter_tag, paginated_table


def row(orf, call, label, score, taxon, flags, gene=""):
    sort_values = {3: score} if score is not None else {}
    return dict(id=orf, cells=[label, orf, gene, "NA" if score is None else f"{score:.3f}", taxon, flags],
                classification=call, sort_values=sort_values)


class ColumnFilterTests(unittest.TestCase):
    def table(self):
        rows = [row("a", "hgt_candidate", "HGT", 0.41, "g__Calothrix", ""),
                row("b", "hgt_candidate", "HGT (limited support)", 0.02, "g__Nostoc_B",
                    "50% RBH fallback; Best outside RBH / query self 0.812"),
                row("c", "hgt_candidate", "HGT (limited support)", None, "g__Nostoc",
                    "Best outside RBH / query self 0.700"),
                row("d", "vertical_compatible", "Orthologous", -0.2, "g__Nostoc", "", gene="gyrB")]
        headings = ["Prediction", "ORF ID", "Gene", "ORF score", "Candidate taxon", "Flags"]
        page = paginated_table("genes", headings, rows, classifications=INHERITANCE_LABELS, multi_value={5: "; "})
        data = json.loads(re.search(r'data-role="data">(.*?)</script>', page).group(1))
        return page, data["rows"]

    def test_filter_row_follows_headings(self):
        page, _ = self.table()
        self.assertLess(page.index('</tr>\n<tr class="column-filters">'), page.index('</thead>'))
        for column, kind in enumerate(("select", "text", "select", "number", "select", "tags")):
            self.assertIn(f'data-filter-column="{column}" aria-label=', page)
            self.assertRegex(page, f'data-filter-column="{column}"[^>]*data-filter-type="{kind}"')
        self.assertIn('data-role="clear-filters"', page)

    def test_prediction_filter_lists_groups_and_labels(self):
        page, _ = self.table()
        self.assertIn('<optgroup label="HGT"><option value="hgt_candidate">All HGT (3)</option>'
                      '<option value="=HGT">HGT (1)</option>'
                      '<option value="=HGT (limited support)">HGT (limited support) (2)</option></optgroup>', page)
        self.assertIn('<option value="vertical_compatible">Orthologous (1)</option>', page)
        self.assertIn('<option value="unresolved">Unknown (0)</option>', page)

    def test_flags_become_tags_without_per_gene_numbers(self):
        page, rows = self.table()
        self.assertEqual(filter_tag(" Best outside RBH / query self 0.812 "), "Best outside RBH / query self")
        self.assertEqual(rows[1]["tags"], {"5": ["50% RBH fallback", "Best outside RBH / query self"]})
        self.assertNotIn("tags", rows[0])
        self.assertIn('<option value="Best outside RBH / query self">Best outside RBH / query self (2)</option>', page)
        self.assertIn('<option value="@none">(none) (2)</option>', page)

    def test_blank_cells_are_selectable(self):
        page, _ = self.table()
        self.assertIn('<option value="=">(blank) (3)</option>', page)

    def test_unfilterable_columns_have_no_control(self):
        rows = [dict(id="a", cells=["HGT", "a", ""], classification="hgt_candidate")]
        page = paginated_table("orfs", ["Prediction", "ORF ID", "Plot"], rows, classifications=INHERITANCE_LABELS,
                               unsortable=(2,), unfilterable=(2,))
        self.assertNotIn('data-filter-column="2"', page)
        self.assertIn('<th></th></tr></thead>', page)

    def test_many_text_values_offer_suggestions(self):
        rows = [dict(id=str(i), cells=[f"g__Genus{i}"]) for i in range(30)]
        page = paginated_table("t", ["Candidate taxon"], rows)
        self.assertIn('list="t-filter-0" data-filter-type="text"', page)
        self.assertIn('<option value="g__Genus29"></option>', page)

    def test_sort_control_sits_above_the_table(self):
        rows = [dict(id="a", cells=["HGT", "a", "0.1", ""], classification="hgt_candidate",
                     sort_values={2: 0.1, "donor_normalized_bitscore": 0.8})]
        page = paginated_table("genes", ["Prediction", "ORF ID", "ORF score", "Plot"], rows, unsortable=(3,),
                               extra_sorts=[("Normalized bit score, distal", "donor_normalized_bitscore")])
        self.assertLess(page.index('data-role="sort-column"'), page.index("<table"))
        self.assertIn('<option value="">Table order</option><option value="0">Prediction</option>'
                      '<option value="1">ORF ID</option><option value="2">ORF score</option>'
                      '<option value="donor_normalized_bitscore">Normalized bit score, distal</option></select>', page)
        self.assertIn('<option value="desc">High → low</option><option value="asc">Low → high</option>', page)
        self.assertIn('"donor_normalized_bitscore":0.8', page)


if __name__ == "__main__":
    unittest.main()
