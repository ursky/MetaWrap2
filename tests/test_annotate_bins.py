import os

import pytest
from _banner import unbanner

from metawrap2.modules import annotate_bins


def test_command_template_formats_cleanly():
    cmd = annotate_bins.PROKKA.format(threads=2, outdir="out/binA", prefix="binA", input="tmp.fa")
    assert "{" not in cmd and "--cpus 2" in cmd and "--outdir out/binA" in cmd
    assert "--prefix binA" in cmd and cmd.endswith("tmp.fa")


def _bins(tmp_path, names):
    folder = tmp_path / "bins"
    folder.mkdir()
    for name in names:
        (folder / (name + ".fa")).write_text(">%s_c1\n%s\n" % (name, "ACGT" * 100))
    return str(folder)


def _annotate_only(wanted):
    """An _annotate_one stand-in that writes a GFF only for the bins in *wanted*."""

    def annotate_one(_args, _tool, _env, outdir, prefix, _tmp_bin, _db):
        if prefix not in wanted:
            os.makedirs(outdir, exist_ok=True)
            return 1
        os.makedirs(outdir, exist_ok=True)
        for extension in (".gff", ".faa", ".ffn"):
            with open(os.path.join(outdir, prefix + extension), "w") as out:
                out.write("##gff-version 3\n")
        return 0

    return annotate_one


def test_a_bin_the_annotator_failed_on_is_skipped_not_fatal(tmp_path, monkeypatch, capsys):
    """One failing bin is warned about and left out, as the message promises.

    The code warned "continuing with the next bin" and then called `error`, which is NoReturn, so
    the run actually stopped on the first bad bin. A failed PROKKA or Bakta essentially never
    leaves a non-empty GFF, so that path was the normal one.
    """
    monkeypatch.setattr(annotate_bins, "_annotate_one", _annotate_only({"bin.2"}))
    out_dir = tmp_path / "out"

    assert annotate_bins.main(["-b", _bins(tmp_path, ["bin.1", "bin.2"]), "-o", str(out_dir)]) == 0

    text = unbanner(capsys.readouterr().out)
    assert "bin.1" in text and "continuing with the next bin" in text
    assert os.path.isfile(os.path.join(str(out_dir), "bin_translated_genes", "bin.2.faa"))
    # The failed bin's empty directory is skipped by the formatting stage, not copied from.
    assert not os.path.isfile(os.path.join(str(out_dir), "bin_translated_genes", "bin.1.faa"))


def test_every_bin_failing_is_an_error(tmp_path, monkeypatch):
    """No bin annotated means a common cause, usually a missing database, so the run stops."""
    monkeypatch.setattr(annotate_bins, "_annotate_one", _annotate_only(set()))
    with pytest.raises(SystemExit):
        annotate_bins.main(["-b", _bins(tmp_path, ["bin.1", "bin.2"]), "-o", str(tmp_path / "out")])
