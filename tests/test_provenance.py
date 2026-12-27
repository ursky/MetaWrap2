import json

from metawrap2.provenance import RunRecorder


def _make_recorder(module, inputs):
    return RunRecorder(
        module=module,
        version="2.0.0",
        parameters={"threads": 4},
        config_file=None,
        conda_env="metawrap2-%s" % module,
        databases={},
        inputs=inputs,
        command_line=["metawrap2", module],
    )


def _finalize(rec, out, **kw):
    kw.setdefault("capture_versions", False)  # keep unit tests hermetic (no subprocess probes)
    rec.finalize(str(out), **kw)


def test_finalize_writes_three_files(tmp_path):
    rec = _make_recorder("binning", [])
    rec.record_command("metabat2 -i a.fa -t 4")
    out = tmp_path / "binning_out"
    _finalize(rec, out)
    for name in ("run_config.json", "run_commands.txt", "provenance.txt"):
        assert (out / name).exists(), name
    cfg = json.loads((out / "run_config.json").read_text())
    assert cfg["module"] == "binning"
    assert cfg["commands"] == ["metabat2 -i a.fa -t 4"]
    cmds = (out / "run_commands.txt").read_text()
    assert "metawrap2 binning" in cmds and "metabat2 -i a.fa -t 4" in cmds


def test_a_step_run_as_a_module_records_a_runnable_command(tmp_path, monkeypatch):
    """Under ``python -m metawrap2.cli`` argv[0] is cli.py's path, which cannot be run.

    ``metawrap2 run`` starts every step that way, so each step recorded a path to
    ``site-packages/metawrap2/cli.py`` as its reproducer.
    """
    from metawrap2 import provenance

    monkeypatch.setattr(
        provenance.sys, "argv", ["/env/lib/site-packages/metawrap2/cli.py", "binning", "-o", "out"]
    )
    monkeypatch.chdir(tmp_path)
    rec = RunRecorder(
        module="binning",
        version="2.0.0",
        parameters={},
        config_file=None,
        conda_env=None,
        databases={},
        inputs=[],
    )
    assert rec.command_line == ["metawrap2", "binning", "-o", "out"]
    out = tmp_path / "out"
    _finalize(rec, out)
    cfg = json.loads((out / "run_config.json").read_text())
    assert cfg["working_directory"] == str(tmp_path)
    lines = (out / "run_commands.txt").read_text().splitlines()
    # The relative -o only means something from the directory the run started in.
    assert lines[2] == provenance.reproducer(["metawrap2", "binning", "-o", "out"], str(tmp_path))
    assert lines[2].startswith("cd ") and lines[2].endswith("&& metawrap2 binning -o out")
    assert "&& metawrap2 binning -o out" in (out / "provenance.txt").read_text()
    # An installed entry point is kept as it was typed.
    assert provenance.invoked_command(["/opt/bin/metawrap2", "qc"]) == ["/opt/bin/metawrap2", "qc"]
