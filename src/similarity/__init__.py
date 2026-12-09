"""Phenotype similarity measures over the HPO ontology."""

from src.similarity.information_content import IC
from src.similarity.resnik import Resnik

__all__ = ["IC", "Resnik"]
