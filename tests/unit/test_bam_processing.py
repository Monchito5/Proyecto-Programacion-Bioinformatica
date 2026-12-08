"""Unit tests for run_bam_processing."""

from __future__ import annotations

from pathlib import Path

from scripts.run_bam_processing import process_bam


class FakeResult:
    returncode = 0
    stdout = "mock_output\n"
    stderr = ""


def test_process_bam_rejects_missing_input(tmp_path: Path) -> None:
    missing = tmp_path / "nope.bam"
    out_bam = tmp_path / "out" / "sample.sorted.bam"

    def fake_run(cmd, capture_output=True, text=True):
        return type("Res", (), {"returncode": 1, "stdout": "", "stderr": "samtools error"})()

    code = process_bam(
        missing,
        "YEAST_001",
        out_bam,
        tmp_path / "out" / "sample.bam.bai",
        tmp_path / "out" / "sample.flagstat.txt",
        tmp_path / "out" / "sample.coverage.tsv",
        run_fn=fake_run,
    )
    assert code != 0


def test_process_bam_missing_tool(tmp_path: Path) -> None:
    input_bam = tmp_path / "input.bam"
    input_bam.write_bytes(b"BAM\x01\x02\x03\x04")
    out_bam = tmp_path / "out" / "sample.sorted.bam"

    def fake_run(cmd, capture_output=True, text=True):
        raise FileNotFoundError("samtools")

    code = process_bam(
        input_bam,
        "YEAST_001",
        out_bam,
        tmp_path / "out" / "sample.bam.bai",
        tmp_path / "out" / "sample.flagstat.txt",
        tmp_path / "out" / "sample.coverage.tsv",
        run_fn=fake_run,
    )
    assert code == 127


def test_process_bam_order_quickcheck_and_single_metrics(tmp_path: Path) -> None:
    input_bam = tmp_path / "input.bam"
    input_bam.write_bytes(b"BAM\x01\x02\x03\x04")
    out_dir = tmp_path / "out"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_bam = out_dir / "sample.sorted.bam"
    out_bai = out_dir / "sample.sorted.bam.bai"
    out_flagstat = out_dir / "sample.flagstat.txt"
    out_coverage = out_dir / "sample.coverage.tsv"

    cmds: list[list[str]] = []

    def fake_run(cmd, capture_output=True, text=True):
        cmds.append(cmd)
        sub = cmd[1]
        if sub in {"sort", "fixmate", "markdup"}:
            if "-o" in cmd:
                Path(cmd[cmd.index("-o") + 1]).write_bytes(b"bam")
            else:
                Path(cmd[-1]).write_bytes(b"bam")
        elif sub == "index":
            Path(cmd[-1]).write_bytes(b"bai")
        return FakeResult()

    code = process_bam(
        input_bam,
        "YEAST_001",
        out_bam,
        out_bai,
        out_flagstat,
        out_coverage,
        threads=4,
        run_fn=fake_run,
    )
    assert code == 0
    assert out_bam.is_file()
    assert out_bai.is_file()
    assert out_flagstat.read_text(encoding="utf-8") == "mock_output\n"
    assert out_coverage.read_text(encoding="utf-8") == "mock_output\n"

    subcmds = [c[1] for c in cmds]
    assert subcmds == [
        "sort",
        "fixmate",
        "sort",
        "markdup",
        "index",
        "quickcheck",
        "flagstat",
        "coverage",
    ]
    assert "-n" in cmds[0]
    assert "-m" in cmds[0] and "64M" in cmds[0]
    assert "-n" not in cmds[2]
    assert "-m" in cmds[2] and "64M" in cmds[2]
    assert "-r" not in cmds[3]
