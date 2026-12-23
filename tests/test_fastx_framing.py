"""Regression tests: truncated or misframed FASTQ/FASTA must fail closed instead of silently dropping reads."""

from __future__ import annotations

import random
import subprocess
from pathlib import Path

import pytest

from carina.assembler import find_or_build_core


def _reads(n: int, length: int) -> list[tuple[str, str]]:
    rng = random.Random(7)
    genome = "".join(rng.choice("ACGT") for _ in range(4 * length))
    starts = [rng.randrange(len(genome) - length) for _ in range(n)]
    return [(genome[s : s + length], "I" * length) for s in starts]


def _fq(reads: list[tuple[str, str]]) -> str:
    return "".join(f"@r\n{s}\n+\n{q}\n" for s, q in reads)


def _fa(reads: list[tuple[str, str]]) -> str:
    return "".join(f">r\n{s}\n" for s, _ in reads)


def _malformed(reads: list[tuple[str, str]]) -> dict[str, str]:
    k = len(reads) // 2
    head, (seq, qual), tail = _fq(reads[:k]), reads[k], _fq(reads[k + 1 :])
    return {
        "trunc_seq": head + f"@r\n{seq[:-9]}",
        "trunc_plus": head + f"@r\n{seq}\n+\n",
        "trunc_qual": head + f"@r\n{seq}\n+\n{qual[:-9]}",
        "missing_plus": head + f"@r\n{seq}\n{qual}\n" + tail,
        "missing_header": head + f"{seq}\n+\n{qual}\n" + tail,
        "fasta_then_fastq": _fa(reads[:k]) + tail,
    }


def _run(tmp_path: Path, text: str, *extra: str) -> subprocess.CompletedProcess[str]:
    src = tmp_path / "in.fastx"
    src.write_text(text)
    cmd = [str(find_or_build_core()), "--reads", str(src), "--out", str(tmp_path / "out.fa"), "-t", "1", *extra]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=120)


CASES = ["trunc_seq", "trunc_plus", "trunc_qual", "missing_plus", "missing_header", "fasta_then_fastq"]


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("length,extra", [(150, ()), (2000, ()), (2000, ("--external-mem",))], ids=["short", "inmem", "ext"])
def test_malformed_fastx_fails_closed(tmp_path: Path, case: str, length: int, extra: tuple[str, ...]) -> None:
    proc = _run(tmp_path, _malformed(_reads(40, length))[case], *extra)
    assert proc.returncode == 2 and "truncated input" in proc.stderr, proc.stderr
    assert not (tmp_path / "out.fa").exists()


@pytest.mark.parametrize("length,extra", [(150, ()), (2000, ()), (2000, ("--external-mem",))], ids=["short", "inmem", "ext"])
def test_wellformed_fastx_variants_match(tmp_path: Path, length: int, extra: tuple[str, ...]) -> None:
    text = _fq(_reads(40, length))
    outs = set()
    for variant in (text, text[:-1], text.replace("\n", "\r\n"), text + "\n", text + "@empty\n\n+\n"):
        proc = _run(tmp_path, variant, *extra)
        assert proc.returncode == 0, proc.stderr
        outs.add((tmp_path / "out.fa").read_bytes())
    assert len(outs) == 1
