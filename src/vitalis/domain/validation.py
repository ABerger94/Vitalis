"""Structured validation results shared by every validator in VITALIS.

Validators never raise on the first problem; they collect every issue so that a user
can see the complete state of a model at once.
"""

from __future__ import annotations

from collections.abc import Iterable
from enum import StrEnum

from pydantic import BaseModel, ConfigDict, Field


class Severity(StrEnum):
    INFO = "info"
    WARNING = "warning"
    ERROR = "error"


class ValidationIssue(BaseModel):
    model_config = ConfigDict(frozen=True)

    code: str
    severity: Severity
    message: str
    subject_id: str | None = None

    def __str__(self) -> str:
        subject = f" [{self.subject_id}]" if self.subject_id else ""
        return f"{self.severity.value.upper()} {self.code}{subject}: {self.message}"


class ValidationReport(BaseModel):
    issues: list[ValidationIssue] = Field(default_factory=list)

    def add(
        self, code: str, severity: Severity, message: str, subject_id: object | None = None
    ) -> None:
        self.issues.append(
            ValidationIssue(
                code=code,
                severity=severity,
                message=message,
                subject_id=None if subject_id is None else str(subject_id),
            )
        )

    def error(self, code: str, message: str, subject_id: object | None = None) -> None:
        self.add(code, Severity.ERROR, message, subject_id)

    def warning(self, code: str, message: str, subject_id: object | None = None) -> None:
        self.add(code, Severity.WARNING, message, subject_id)

    def info(self, code: str, message: str, subject_id: object | None = None) -> None:
        self.add(code, Severity.INFO, message, subject_id)

    def extend(self, other: ValidationReport | Iterable[ValidationIssue]) -> None:
        self.issues.extend(other.issues if isinstance(other, ValidationReport) else other)

    @property
    def errors(self) -> list[ValidationIssue]:
        return [i for i in self.issues if i.severity is Severity.ERROR]

    @property
    def warnings(self) -> list[ValidationIssue]:
        return [i for i in self.issues if i.severity is Severity.WARNING]

    @property
    def is_valid(self) -> bool:
        return not self.errors

    def codes(self) -> set[str]:
        return {i.code for i in self.issues}

    def raise_if_invalid(self, context: str = "model") -> None:
        if not self.is_valid:
            raise ModelValidationError(context, self)

    def __str__(self) -> str:
        return "\n".join(str(i) for i in self.issues) or "no issues"


class ModelValidationError(ValueError):
    def __init__(self, context: str, report: ValidationReport) -> None:
        self.report = report
        lines = "\n  ".join(str(e) for e in report.errors)
        super().__init__(f"{context} failed validation:\n  {lines}")
