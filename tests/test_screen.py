"""Synthetic end-to-end tests: build clones of known genotype, screen, check.

Run with:  python -m pytest tests/ -v     (or just: python tests/test_screen.py)
"""
import importlib.util
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ENGINE = os.path.join(ROOT, "20261202_sanger_screen.py")
MAKER = os.path.join(ROOT, "make_test_data.py")


def _load():
    spec = importlib.util.spec_from_file_location("sanger_engine", ENGINE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_synthetic_plate_calls():
    """Each synthetic clone must get the genotype it was built with."""
    work = tempfile.mkdtemp()
    subprocess.run([sys.executable, MAKER], cwd=work, check=True)
    out = os.path.join(work, "out")
    subprocess.run([sys.executable, ENGINE, "screen",
                    "--ref", os.path.join(work, "test", "ref.fa"),
                    "--sanger", os.path.join(work, "test"),
                    "--expect", "exon+60A>G",
                    "--outdir", out, "--no-alignments"], check=True)
    tsv = [f for f in os.listdir(out) if f.endswith("_screen.tsv")][0]
    calls = {}
    with open(os.path.join(out, tsv)) as fh:
        next(fh)
        for line in fh:
            p = line.split("\t")
            calls[p[0]] = p[1]
    expected = {
        "clone01_WT.seq": "WT",
        "clone02_hom_edit.seq": "HOM_KNOCK-IN",
        "clone03_del1_frameshift.seq": "INDEL",
        "clone04_del3_inframe.seq": "INDEL",
        "clone05_offtarget_snv.seq": "OTHER_VARIANT",
        "clone06_reverse_primer.seq": "WT",
        "clone07_het_edit.ab1": "HET_KNOCK-IN",
        "clone08_hom_edit_trace.ab1": "HOM_KNOCK-IN",
    }
    for name, want in expected.items():
        assert calls.get(name) == want, \
            f"{name}: expected {want}, got {calls.get(name)}"


def test_frameshift_is_flagged_as_knockout():
    work = tempfile.mkdtemp()
    subprocess.run([sys.executable, MAKER], cwd=work, check=True)
    out = os.path.join(work, "out")
    subprocess.run([sys.executable, ENGINE, "screen",
                    "--ref", os.path.join(work, "test", "ref.fa"),
                    "--sanger", os.path.join(work, "test"),
                    "--outdir", out, "--no-alignments"], check=True)
    tsv = [f for f in os.listdir(out) if f.endswith("_screen.tsv")][0]
    text = open(os.path.join(out, tsv)).read()
    assert "frameshift (knock-out candidate)" in text
    assert "in-frame indel" in text


def test_expect_rejects_a_wrong_reference_base():
    mod = _load()
    try:
        mod.parse_expect("1Z>A", "ACGTACGT", None)
    except SystemExit:
        return
    raise AssertionError("a wrong reference base should have been rejected")


if __name__ == "__main__":
    test_synthetic_plate_calls()
    test_frameshift_is_flagged_as_knockout()
    test_expect_rejects_a_wrong_reference_base()
    print("all tests passed")
