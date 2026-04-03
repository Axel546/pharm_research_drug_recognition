# NPS Classifier — Digitally Defining Illegality

A computational tool for structural screening of Novel Psychoactive Substances (NPS) under Ireland's Misuse of Drugs Act 1977 (as amended).

The application uses cheminformatics techniques — SMARTS-based substructure matching, Morgan-fingerprint similarity scoring, and automated ring-substituent analysis — to determine whether a given chemical structure falls within the generic structural definitions in the Act.

**Live demo:** [https://nps-classifier.up.railway.app](https://nps-classifier.up.railway.app) *(if hosted)*

---

## How It Works

The classification pipeline processes a molecule through four sequential stages:

### 1. Input Parsing

The user supplies a molecule as a SMILES string (typed or drawn via the built-in JSME sketcher). RDKit parses this into an internal molecular graph.

### 2. Exclusion Check

Before any pattern matching, the molecule is compared against a list of explicitly excluded substances using **canonical SMILES identity** (not substructure matching). Under the Act, methoxyphenamine is excluded from the phenethylamine generic clause even though it is structurally a substituted phenethylamine. If the molecule is excluded, the result records `matched=True` (the structure does match the scaffold) with `excluded=True` and the statutory reason — this distinction is legally meaningful.

### 3. SMARTS Substructure Matching

The molecule is tested against SMARTS patterns encoding the six phenethylamine backbone variants defined in the Act:

| Backbone | Description |
|---|---|
| Phenethylamine | C₆H₅–CH₂–CH₂–NH₂ |
| N-alkylphenethylamine | C₆H₅–CH₂–CH₂–NHR |
| α-Methylphenethylamine | Amphetamine backbone |
| N-alkyl-α-methylphenethylamine | Methamphetamine backbone |
| α-Ethylphenethylamine | Ethyl variant |
| N-alkyl-α-ethylphenethylamine | Ethyl + N-alkyl variant |

Each SMARTS pattern requires the phenethylamine core **and at least one aromatic ring substituent** — an unsubstituted backbone (e.g. plain amphetamine) does not fall under the generic clause (those are controlled as individually named substances). The `[cH0]` atom primitive detects substituted ring carbons at ortho, meta, and para positions.

### 4. Similarity Scoring

Matched molecules are scored against a reference panel of known phenethylamines (MDMA, 2C-B, mescaline, DOB, DOM, PMA, 25I-NBOMe, etc.) using Morgan fingerprints (radius 2, 2048 bits) and Tanimoto similarity. The maximum similarity score determines a confidence label:

| Confidence | Condition |
|---|---|
| **High** | Matched + not excluded + similarity ≥ 0.5 |
| **Medium** | Matched + not excluded + similarity < 0.5 |
| **Excluded** | Molecule is on the exclusion list |
| **Low — similarity only** | No SMARTS match but similarity ≥ 0.4 |
| **None** | No match and low similarity |

### 5. Ring Substituent Analysis

For matched (non-excluded) molecules, the tool identifies and classifies each substituent on the aromatic ring:

- **Position** relative to the chain attachment (ortho / meta / para)
- **Type** (halide, alkoxy, alkylenedioxy, alkyl, hydroxyl, nitro, cyano, trifluoromethyl, amino)
- **Qualifying status** — whether the substituent is one of the four types specified in the Act's generic clause (alkyl, alkoxy, alkylenedioxy, halide)

This is an annotation layer only and does not change the match verdict.

---

## Project Structure

```
nps_classifier/
├── engine/                    # Standalone cheminformatics library (no Django)
│   ├── matching.py            # Core pipeline: parse → exclude → match → score
│   ├── models.py              # MatchResult dataclass
│   ├── scoring.py             # Morgan fingerprint similarity scoring
│   ├── substituents.py        # Ring substituent detection and classification
│   ├── utils.py               # Shared utilities
│   └── smarts/                # SMARTS pattern definitions
│       ├── phenethylamines.py  # Patterns + exclusions for phenethylamine class
│       └── registry.py        # Drug-class registry (extensible)
├── webapp/                    # Django presentation layer
│   ├── nps_web/               # Django project config
│   │   ├── settings.py
│   │   ├── urls.py
│   │   └── wsgi.py
│   └── classifier/            # Django app
│       ├── forms.py           # SMILES input form
│       ├── views.py           # Index, classify, molecule SVG views
│       ├── urls.py            # URL routing
│       ├── templates/classifier/
│       │   ├── base.html      # Base template + CSS
│       │   ├── index.html     # Home page with SMILES input + JSME sketcher
│       │   └── results.html   # Classification results display
│       └── static/jsme/       # JSME molecule editor (local)
├── tests/                     # Pytest test suite
│   ├── test_phenethylamines.py # SMARTS pattern validation
│   ├── test_matching.py       # Full pipeline integration tests
│   └── test_substituents.py   # Ring substituent analysis tests
├── requirements.txt
├── Dockerfile
└── manage.py
```

The `engine/` package is a standalone library with no web framework dependencies. The `webapp/` package is a thin Django presentation layer that imports and calls `engine.matching.check_smiles()`. This separation means the engine can be used as a Python library, in Jupyter notebooks, or from the command line without Django.

---

## Installation

### Prerequisites

- **Python 3.10+**
- **RDKit** — a C++ cheminformatics library with Python bindings. RDKit cannot be installed with `pip` alone; it requires conda or a system package manager.

### Option A: Conda (recommended)

```bash
git clone https://github.com/Axel546/pharm_research_drug_recognition.git
cd pharm_research_drug_recognition/nps_classifier

conda create -n nps python=3.10 rdkit -c conda-forge -y
conda activate nps

pip install -r requirements.txt
```

### Option B: Docker

```bash
git clone https://github.com/Axel546/pharm_research_drug_recognition.git
cd pharm_research_drug_recognition/nps_classifier

docker build -t nps-classifier .
docker run -p 8000:8000 nps-classifier
```

The app will be available at `http://localhost:8000`.

---

## Running Locally

### Start the Django development server

```bash
cd nps_classifier
python manage.py runserver
```

Open `http://127.0.0.1:8000` in your browser.

### Run the test suite

```bash
cd nps_classifier
python -m pytest tests/ -v
```

### Use the engine as a Python library

```python
from engine.matching import check_smiles

results = check_smiles("CNC(C)Cc1ccc2OCOc2c1")  # MDMA

for r in results:
    print(f"{r.class_name}: matched={r.matched}, "
          f"excluded={r.excluded}, "
          f"similarity={r.similarity_score:.2f}")
    for sub in r.ring_substituents:
        print(f"  {sub['position']} — {sub['detail']} ({sub['type']}, "
              f"qualifying={sub['qualifying']})")
```

---

## Deployment

The project is configured for deployment on [Railway](https://railway.app) (or any Docker-compatible platform).

### Railway deployment

1. Connect your GitHub repo to Railway
2. Set the **root directory** to `nps_classifier`
3. Set these **environment variables** in Railway:

| Variable | Value |
|---|---|
| `DJANGO_SECRET_KEY` | A long random string |
| `DJANGO_DEBUG` | `False` |
| `DJANGO_ALLOWED_HOSTS` | `your-app.up.railway.app` |
| `CSRF_TRUSTED_ORIGINS` | `https://your-app.up.railway.app` |

Railway will detect the Dockerfile and build automatically on each push.

---

## Extending to New Drug Classes

The registry is designed so adding a new structural class (e.g. cathinones, tryptamines) requires:

1. Create a new pattern module in `engine/smarts/` (e.g. `cathinones.py`) with `PATTERNS`, `EXCLUSIONS`, `get_patterns()`, and `get_exclusions()`
2. Add one line in `engine/smarts/registry.py` to register it
3. Optionally add reference molecules in `engine/scoring.py` for similarity scoring

---

## Known Limitations

- **Over-inclusion of hydroxyl substituents:** The `[cH0]` SMARTS primitive detects *any* non-hydrogen ring substituent, including hydroxyl groups. This means molecules like dopamine (a natural neurotransmitter with two ring hydroxyls) will match the SMARTS patterns even though hydroxyl is not one of the four qualifying substituent types in the Act. The substituent analysis correctly flags these as "not specified in Act's generic clause", but the binary match verdict remains `True`.
- **N,N-disubstituted amines:** The SMARTS patterns use `[NX3;H1,H2]` to match primary and secondary amines. Tertiary amines (e.g. N,N-diethyl variants) do not match, which may be a gap depending on legal interpretation.
- **Single drug class:** Currently covers phenethylamines only. The architecture supports additional classes but they have not yet been implemented.

---

## Legal Disclaimer

This tool is a research prototype intended for academic and educational use only. Classification results do not constitute legal advice. Refer to the Misuse of Drugs Act 1977 (as amended) and qualified legal counsel for authoritative determinations.

---

## License

This project was developed as part of a pharmaceutical research project at university.
