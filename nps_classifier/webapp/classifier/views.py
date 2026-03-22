from django.shortcuts import render

from engine.matching import check_smiles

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

    return render(request, "classifier/results.html", {
        "smiles": smiles,
        "results": results,
        "has_results": len(results) > 0,
    })
