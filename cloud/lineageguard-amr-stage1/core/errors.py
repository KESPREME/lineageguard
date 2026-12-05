class SealedPathError(PermissionError):
    """A development entry point was pointed at a sealed or custodian path."""


class UnsealRequired(PermissionError):
    """Sealed labels were requested without a logged unseal call."""


class BannedInputError(ValueError):
    """A banned table or column was loaded into features, labels, or prompts."""


class Stage1Boundary(RuntimeError):
    """Stage 1 does not evaluate sealed held-out lineages."""


class DataGap(RuntimeError):
    """A required public file is absent. Callers must not invent the result."""
