from django import forms


class SmilesForm(forms.Form):
    smiles = forms.CharField(
        max_length=2000,
        label="SMILES notation",
        widget=forms.TextInput(attrs={
            "placeholder": "e.g. CNC(C)Cc1ccc2OCOc2c1",
            "autocomplete": "off",
            "spellcheck": "false",
        }),
    )
