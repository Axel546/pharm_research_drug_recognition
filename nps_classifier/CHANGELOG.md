# Changelog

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
