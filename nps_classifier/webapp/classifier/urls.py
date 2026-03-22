from django.urls import path

from . import views

app_name = "classifier"

urlpatterns = [
    path("", views.index, name="index"),
    path("classify/", views.classify, name="classify"),
    path("molecule_svg/", views.molecule_svg, name="molecule_svg"),
]
