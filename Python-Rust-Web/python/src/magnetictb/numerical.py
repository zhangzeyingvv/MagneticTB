"""Immutable numerical provenance and output adapters. No Python algebra."""

from dataclasses import dataclass
from collections.abc import Mapping
from typing import Any
import warnings


class NumericalReconstructionWarning(UserWarning):
    """The selected solver verifies candidates numerically, never exactly."""


NUMERICAL_WARNING = (
    "NumericalReconstruction returns numerically validated candidates, not exact "
    "identities or an exact nullity certificate (ExactVerified=false)."
)


def warn_numerical_result(provenance=None) -> None:
    """Expose Rust diagnostics on both fresh and cached API results; no math here."""
    messages = set()
    def collect(value):
        if isinstance(value, Mapping):
            diagnostics = value.get("warnings", ())
            if isinstance(diagnostics, (tuple, list)):
                messages.update(item for item in diagnostics if isinstance(item, str))
            for child in value.values():
                collect(child)
        elif isinstance(value, (tuple, list)):
            for child in value:
                collect(child)
    collect(provenance)
    detail = " " + "; ".join(sorted(messages)) if messages else ""
    warnings.warn(NUMERICAL_WARNING + detail, NumericalReconstructionWarning, stacklevel=3)


@dataclass(frozen=True)
class NumericalCoefficient:
    """A Rust decimal candidate. Intentionally NOT ExactExpr/CyclotomicElement."""

    real_decimal: str
    imaginary_decimal: str
    precision: int = 50

    @property
    def exact_verified(self) -> bool:
        return False

    def __str__(self) -> str:
        return f"~({self.real_decimal} + ({self.imaginary_decimal})*i)"

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": "approximate_complex_decimal",
            "real": self.real_decimal,
            "imaginary": self.imaginary_decimal,
            "precision": self.precision,
            "exact_verified": False,
            "source": "NumericalReconstruction",
        }


@dataclass(frozen=True)
class NumericalMatrix:
    """Read-only matrix of numerical candidates, including empty matrices."""

    rows: tuple[tuple[NumericalCoefficient, ...], ...]
    shape: tuple[int, int]

    @property
    def exact_verified(self) -> bool:
        return False

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": "approximate_matrix", "shape": list(self.shape),
            "entries": [[entry.to_dict() for entry in row] for row in self.rows],
            "precision": 50, "exact_verified": False,
            "source": "NumericalReconstruction",
        }
