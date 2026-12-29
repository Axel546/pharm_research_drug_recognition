# Changelog

## v1.2.1 — 2026-12-29

### Changed

- Deuterium and other hydrogen isotopes are treated as ordinary hydrogen for classification. A deuterated analogue is classified the same as its parent, including SMARTS matching, the exclusion check, the four post-match checks, substituent analysis, No match explanations, and similarity scoring. The deuterium advisory still appears, with unchanged wording, and the drawn structure still shows the original input.

### Notes

- Table 1 results are unchanged. Among the PiHKAL set, only 4-D (#50) and Beta-D (#51) change: their similarity and closest reference now match the undeuterated parent, and 4-D’s ring CD₃ is labelled alkyl again. Both remain Match.

## v1.2.0 — 2026-12-29

### Changed

- Ring alkyl and alkoxy groups now qualify only when they are pure alkyl (CₙH₂ₙ₊₁), the same rule already used for N-alkyl. Other groups are named and marked non-qualifying: aryloxy, arylalkoxy, haloalkoxy, alkenyloxy, alkynyloxy, cycloalkoxy, cycloalkylalkoxy, substituted alkoxy, aryl, arylalkyl, haloalkyl, alkenyl, alkynyl, cycloalkyl, cycloalkylalkyl, and substituted alkyl.
- A ring atom is treated as a fused-ring junction only when it belongs to more than one ring. A separate cyclopropyl or phenyl substituent is no longer labelled “fused ring”.
- Alkylenedioxy bridges of any length now qualify. A four-carbon bridge is labelled `butylenedioxy`; longer bridges stay `alkylenedioxy`. Bridge substituents must still be pure alkyl.
- The statutory citation now names both the Act and the Regulations. Each result card shows “Definition evaluated:” followed by that citation.
- `scripts/run_validation.py` reports PiHKAL agreement against both the submitted Table S1 classification and the current expert classification, and can run an external CSV set.

### Notes

- 4T-MMDA-2 is not covered by the clause. Its –S–CH₂–O– bridge is bivalent and is not alkylenedioxy. The app already rejected it; the classification logic is unchanged.
- Table 1 and PiHKAL match verdicts are unchanged from v1.1.1. Substituent labels change for compounds whose ring groups are not pure alkyl or alkoxy.

## v1.1.1 — 2026-12-27

### Changed

- Removed the version footer from the web pages. The app version, git commit, RDKit version, Django version and Python version are now logged once at startup.
- Softened the fused-ring rejection message so it no longer states an unsettled claim about –S–CH2–O– bridges. 4T-MMDA-2 is still rejected.
- Alkylenedioxy bridge substituents must now be pure alkyl groups all the way out. A bridge substituent such as –CH2OH is no longer treated as alkylenedioxy.
- The results-page similarity line no longer repeats the score.

### Notes

- Classification results for the Table 1 and PiHKAL sets are unchanged apart from the fused-ring message wording.

## v1.1.0 — 2026-12-27

### Fixed

- Corrected the stored reference structures for 2C-B, 2C-I, DOB, DOM, and 25I-NBOMe so they are the true 2,5-dimethoxy-4-X isomers. Each reference compound now scores 1.00 against itself.
- Replaced the same wrong SMILES in tests, the Shulgin smoke-test script, and the home-page 2C-B example.
- Recognised alkylenedioxy bridges beyond methylenedioxy (ethylenedioxy, propylenedioxy, and alkyl-substituted bridges). EDMA and MEDA now match.
- Made the methoxyphenamine exclusion ignore stereochemistry and isotope labels.

### Added

- Free-base input warnings for salts, multi-fragment structures, and charged or protonated amines. Classification still runs.
- Deuterium detection from the parsed molecule, with the existing advisory wording unchanged.
- A plain-language rejection reason for every No match, including cases where no backbone SMARTS matches.
- Named annotations for alkylthio, arylthio, alkylsulfinyl, and alkylselanyl ring substituents. These labels do not change the match verdict.
- Closest-reference name and a full reference-score table on the results page.
- A scope notice on the results page, and the app version (plus git commit when available) in the footer.
- `scripts/run_validation.py` for the Table 1 and PiHKAL validation reports.
- Tests covering the corrected references, alkylenedioxy bridges, stereo-insensitive exclusion, input warnings, no-match reasons, and named substituents.

### Notes

- Similarity thresholds, Morgan fingerprint parameters, backbone SMARTS, and the α-carbon and N-alkyl checks are unchanged.
- 4T-MMDA-2 remains rejected as a non-alkylenedioxy fused ring, pending an author decision on –S–CH2–O– bridges.
- Docker was not available locally, so RDKit and Django were not pinned in `requirements.txt` or the `Dockerfile`. Versions recorded at the start of this release: Python 3.10.8, RDKit 2025.09.6, Django 5.0.7.
