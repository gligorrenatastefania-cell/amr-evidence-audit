"""Tests for the table parser and the column-to-drug matcher.

Every case here is a mistake the extractor actually made on a real paper.
"""
import importlib.util
import pathlib
import xml.etree.ElementTree as ET

SPEC = importlib.util.spec_from_file_location(
    "extract_mics", pathlib.Path(__file__).resolve().parents[1] / "scripts" / "extract_mics.py")
ex = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ex)


def grid(xml: str):
    return ex.build_grid(ET.fromstring(xml))


def test_colspan_fills_every_column_it_covers():
    rows = grid('<table><tr><th colspan="3">MIC (mg/L)</th></tr>'
                '<tr><th>CAZ</th><th>MEM</th><th>FEP</th></tr></table>')
    assert rows[0] == ["MIC (mg/L)"] * 3
    assert rows[1] == ["CAZ", "MEM", "FEP"]


def test_rowspan_keeps_later_rows_aligned():
    rows = grid('<table>'
                '<tr><td rowspan="2">K. pneumoniae</td><td>KPC-2</td><td>8</td></tr>'
                '<tr><td>KPC-3</td><td>16</td></tr></table>')
    assert rows[1] == ["K. pneumoniae", "KPC-3", "16"]


def test_a_single_agent_column_is_that_agent():
    assert ex.drug_of("MIC (mg/L) MEM (R > 8)") == "meropenem"


def test_an_inhibitor_column_is_the_protected_agent():
    assert ex.drug_of("MIC (mg/L) a MER-VAB g") == "meropenem-vaborbactam"
    assert ex.drug_of("MIC (mg/L) IPM/REL") == "imipenem-relebactam"
    assert ex.drug_of("MIC (μg/mL) Ceftazidime AVI") == "ceftazidime-avibactam"


def test_a_pair_abbreviation_is_recognised():
    assert ex.drug_of("MIC (mg/L)c,d C/A (R > 8)") == "ceftazidime-avibactam"
    assert ex.drug_of("MIC (µg/mL) FEP-TAN") == "cefepime-taniborbactam"


def test_an_inhibitor_without_a_partner_is_refused():
    # Taniborbactam is given with cefepime in some papers and with cefiderocol
    # in others, so the column alone does not say which was measured.
    assert ex.drug_of("IC50 taniborbactam (µM)") is None


def test_a_fixed_partner_column_is_refused():
    assert ex.drug_of("MIC with cefepime fixed at 8 μg/mL") is None


def test_only_values_on_a_dilution_or_etest_ladder_are_mics():
    assert ex.is_mic("16") and ex.is_mic("≤0.06") and ex.is_mic("0.38")
    assert not ex.is_mic("202826")   # a strain number
    assert not ex.is_mic("21.67")    # a fold change
    assert not ex.is_mic("481")


def test_kinetics_wording_is_detected():
    assert ex.KINETICS.search("IC50 avibactam (µM)")
    assert ex.KINETICS.search("CAZ MIC fold decrease by AVI")
    assert not ex.KINETICS.search("MIC (mg/L) CAZ")
