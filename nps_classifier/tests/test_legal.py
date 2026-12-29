"""Tests for the statutory citation string."""

from engine.legal import LEGAL_CITATION


def test_legal_citation_names_the_act_and_the_regulations():
    assert LEGAL_CITATION == (
        "Phenethylamine generic clause: Misuse of Drugs Act 1977, Schedule, "
        "paragraph 1A(l) (inserted by the Misuse of Drugs (Amendment) Act 2015); "
        "Misuse of Drugs Regulations 2017 (S.I. No. 173 of 2017), Schedule 1, "
        "paragraph 1(l)"
    )
