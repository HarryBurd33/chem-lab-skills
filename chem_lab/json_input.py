"""Read evidence without silently overriding duplicate fields or accepting nonfinite values."""
import json
import math
from pathlib import Path


def _object(pairs):
    obj = {}
    for name, value in pairs:
        if name in obj:
            raise ValueError(f"Duplicate JSON field {name!r}")
        obj[name] = value
    return obj


def _finite(token):
    value = float(token)
    if not math.isfinite(value):
        raise ValueError("JSON numbers must be finite")
    if value == 0.0 and any(c in "123456789" for c in token.lower().partition("e")[0]):
        raise ValueError("A nonzero JSON number would underflow to zero")
    return value


def read_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_object,
                          parse_constant=_finite, parse_float=_finite)
    except (ValueError, RecursionError) as error:
        raise ValueError(f"Invalid JSON in {path.name}: {error}") from error
