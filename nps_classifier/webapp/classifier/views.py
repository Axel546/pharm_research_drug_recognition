from django.http import HttpResponse
from django.shortcuts import render

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from engine.input_checks import (
    DEUTERIUM_WARNING,
    FREE_BASE_WARNING,
    collect_input_warnings_from_smiles,
)
from engine.legal import LEGAL_CITATION
from engine.matching import check_smiles
from engine.scoring import classify_confidence

from .forms import SmilesForm


def index(request):
    """Render the home page with the SMILES input form."""
    form = SmilesForm()
    return render(request, "classifier/index.html", {"form": form})


def classify(request):
    """Handle form submission and display classification results."""
    if request.method != "POST":
        return render(request, "classifier/index.html", {
            "form": SmilesForm(),
        })

    form = SmilesForm(request.POST)
    if not form.is_valid():
        return render(request, "classifier/index.html", {"form": form})

    smiles = form.cleaned_data["smiles"]
    results = check_smiles(smiles)
    warnings = collect_input_warnings_from_smiles(smiles)
    deuterium_warning = DEUTERIUM_WARNING if DEUTERIUM_WARNING in warnings else None
    free_base_warning = FREE_BASE_WARNING if FREE_BASE_WARNING in warnings else None

    result_rows = [
        (
            r,
            classify_confidence(r.matched, r.excluded, r.similarity_score),
            ",".join(str(a) for a in r.highlighted_atoms),
        )
        for r in results
    ]

    return render(request, "classifier/results.html", {
        "smiles": smiles,
        "result_rows": result_rows,
        "has_results": len(results) > 0,
        "deuterium_warning": deuterium_warning,
        "free_base_warning": free_base_warning,
        "input_warnings": warnings,
        "legal_citation": LEGAL_CITATION,
    })


_INVALID_SVG = (
    '<svg xmlns="http://www.w3.org/2000/svg" width="400" height="300">'
    '<rect width="400" height="300" fill="#f0f0f0"/>'
    '<text x="200" y="155" text-anchor="middle" '
    'font-family="sans-serif" font-size="16" fill="#888">'
    'Invalid SMILES</text></svg>'
)


def molecule_svg(request):
    """Return a 2D SVG depiction of a molecule, optionally highlighting atoms."""
    smiles = request.GET.get("smiles", "")
    atoms_str = request.GET.get("atoms", "")

    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None or mol.GetNumAtoms() == 0:
        return HttpResponse(_INVALID_SVG, content_type="image/svg+xml")

    rdDepictor.Compute2DCoords(mol)

    highlight_atoms = [
        int(x) for x in atoms_str.split(",") if x.strip().isdigit()
    ]

    drawer = rdMolDraw2D.MolDraw2DSVG(400, 300)

    if highlight_atoms:
        colors = {a: (1.0, 0.85, 0.55) for a in highlight_atoms}
        drawer.DrawMolecule(
            mol,
            highlightAtoms=highlight_atoms,
            highlightAtomColors=colors,
        )
    else:
        drawer.DrawMolecule(mol)

    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()

    return HttpResponse(svg, content_type="image/svg+xml")
