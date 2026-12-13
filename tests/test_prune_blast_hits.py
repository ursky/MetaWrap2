"""Pruning a MEGABLAST table down to one ranked tax id per hit.

`classify_bins` pipes BLAST's own output in, so the table can be short a column: a trailing blank
line, or a table truncated by a BLAST that was interrupted. That used to reach ``cut[5]`` and kill
the module with an IndexError traceback instead of a message about the table.
"""

from __future__ import annotations

from metawrap2.scripts import prune_blast_hits

NODES = "562\t|\t561\t|\tspecies\t|\n" "561\t|\t543\t|\tgenus\t|\n" "131567\t|\t1\t|\tno rank\t|\n"


def _nodes(tmp_path):
    path = tmp_path / "nodes.dmp"
    path.write_text(NODES)
    return str(path)


def _table(tmp_path, text):
    path = tmp_path / "hits.tab"
    path.write_text(text)
    return str(path)


def test_a_hit_keeps_only_its_first_ranked_tax_id(tmp_path):
    rows = list(
        prune_blast_hits.prune(
            _nodes(tmp_path),
            _table(tmp_path, "c1\t100\t1e-50\t200\t95.0\t131567;562;561\n"),
        )
    )
    assert rows == ["c1\t100\t1e-50\t200\t95.0\t562"]


def test_a_blank_trailing_line_is_skipped_rather_than_crashing(tmp_path):
    rows = list(
        prune_blast_hits.prune(
            _nodes(tmp_path),
            _table(tmp_path, "c1\t100\t1e-50\t200\t95.0\t562\n\n"),
        )
    )
    assert rows == ["c1\t100\t1e-50\t200\t95.0\t562"]


def test_a_line_truncated_mid_row_is_skipped_rather_than_crashing(tmp_path):
    rows = list(
        prune_blast_hits.prune(
            _nodes(tmp_path),
            _table(tmp_path, "c1\t100\t1e-50\t200\t95.0\t562\nc2\t100\t1e-5\n"),
        )
    )
    assert rows == ["c1\t100\t1e-50\t200\t95.0\t562"]


def test_a_hit_with_an_empty_tax_id_column_yields_nothing(tmp_path):
    rows = list(
        prune_blast_hits.prune(
            _nodes(tmp_path),
            _table(tmp_path, "c1\t100\t1e-50\t200\t95.0\t\n"),
        )
    )
    assert rows == []


def test_a_hit_whose_only_tax_id_has_no_wanted_rank_yields_nothing(tmp_path):
    rows = list(
        prune_blast_hits.prune(
            _nodes(tmp_path),
            _table(tmp_path, "c1\t100\t1e-50\t200\t95.0\t131567\n"),
        )
    )
    assert rows == []
