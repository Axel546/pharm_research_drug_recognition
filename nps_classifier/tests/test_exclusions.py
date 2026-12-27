"""
tests.test_exclusions — methoxyphenamine exclusion ignores stereo and isotopes.
"""

from engine.matching import check_smiles
from engine.models import MatchResult


def _phen_result(results: list[MatchResult]) -> MatchResult:
    for r in results:
        if r.class_name == "phenethylamines":
            return r
    raise ValueError("no phenethylamines result found")


def test_methoxyphenamine_r_enantiomer_excluded():
    r = _phen_result(check_smiles("CN[C@@H](C)Cc1ccccc1OC"))
    assert r.excluded is True
    assert r.matched is True


def test_methoxyphenamine_s_enantiomer_excluded():
    r = _phen_result(check_smiles("CN[C@H](C)Cc1ccccc1OC"))
    assert r.excluded is True
    assert r.matched is True


def test_methoxyphenamine_nonstereo_still_excluded():
    r = _phen_result(check_smiles("CNC(C)Cc1ccccc1OC"))
    assert r.excluded is True
    assert r.matched is True


def test_dob_enantiomer_same_result_and_similarity_as_nonstereo():
    stereo = _phen_result(check_smiles("C[C@@H](N)Cc1cc(OC)c(Br)cc1OC"))
    plain = _phen_result(check_smiles("CC(N)Cc1cc(OC)c(Br)cc1OC"))
    assert stereo.matched is plain.matched
    assert stereo.excluded is plain.excluded
    assert stereo.similarity_score == plain.similarity_score
