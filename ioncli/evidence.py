"""One record per invocation. A run ID commits to the manifest and result."""

import hashlib
import json
import os
import re
import tempfile
import uuid
from pathlib import Path

from . import Issue


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encode(obj):
    return json.dumps(obj, separators=(",", ":"), allow_nan=False).encode()


def brief(record):
    return {
        key: value
        for key, value in record.items()
        if key
        not in {
            "input",
            "timing",
            "lags_ps",
            "msd_A2",
            "fit_indices",
            "method",
            "versions",
            "diagnostics",
        }
    }


def save(root, record):
    raw = encode(record)
    manifest = encode(dict(schema=1, nonce=uuid.uuid4().hex, result_sha256=digest(raw)))
    run = "r" + digest(manifest)[:24]
    folder = root / run
    folder.mkdir(parents=True, exist_ok=False)
    # Publish only after the result is complete. A partial write fails verification.
    (folder / "result.json").write_bytes(raw)
    (folder / "manifest.json").write_bytes(manifest)
    return describe(folder, record)


def describe(folder, record):
    return dict(
        record,
        run=folder.name,
        evidence=str(folder / "manifest.json"),
        artifact=str(folder / "result.json"),
    )


def inspect(root, run, field):
    if not re.fullmatch(r"r[a-f0-9]{24}", run):
        raise Issue("INVALID_RUN_ID")
    folder = root / run
    try:
        manifest = (folder / "manifest.json").read_bytes()
        if "r" + digest(manifest)[:24] != run:
            raise Issue("MANIFEST_MISMATCH")
        raw = (folder / "result.json").read_bytes()
        if digest(raw) != json.loads(manifest)["result_sha256"]:
            raise Issue("RESULT_MISMATCH")
        data = describe(folder, json.loads(raw))
    except OSError as exc:
        raise Issue("EVIDENCE_UNAVAILABLE", run=run) from exc
    except (KeyError, ValueError, TypeError) as exc:
        raise Issue("INVALID_EVIDENCE") from exc
    if field == "full":
        return data
    if field == "summary":
        return brief(data)
    if field == "curve":
        if "lags_ps" not in data:
            raise Issue("NO_CURVE", run=run)
        return {key: data[key] for key in ("run", "lags_ps", "msd_A2", "fit_indices")}
    if field not in data:
        raise Issue("FIELD_UNAVAILABLE", run=run, field=field)
    return {"run": run, field: data[field]}


def export(path: Path, data):
    """Publish a complete file only if its name is still unused."""
    location = dict(run=data["run"], evidence=data["evidence"])
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = tempfile.NamedTemporaryFile(dir=path.parent, delete=False)
        try:
            with tmp:
                tmp.write(encode(data))
            try:
                os.link(tmp.name, path)
            except FileExistsError as exc:
                raise Issue("EXPORT_EXISTS", **location) from exc
        finally:
            Path(tmp.name).unlink(missing_ok=True)
    except OSError as exc:
        raise Issue("EXPORT_FAILED", detail=type(exc).__name__, **location) from exc
