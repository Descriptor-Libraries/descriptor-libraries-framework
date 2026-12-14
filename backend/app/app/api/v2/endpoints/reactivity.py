"""
API endpoints for reactivity ratios of pairs of molecules.
Prefixed with /reactivity

A library has reactivity ratios when its database has the table

    reactivity_ratio (m1, m2, ln_r)

with one row per ordered pair of molecules: `m1` and `m2` are molecule IDs and
`ln_r` is the natural logarithm of the reactivity ratio stored for that pair.
The stored values are model predictions, not measurements. The two directions
of a pair are separate rows, (M1, M2) and (M2, M1).

In the answers, seen from one molecule and a partner:

    ln_r12, r12   the row (molecule, partner)
    ln_r21, r21   the row (partner, molecule)

r is exp(ln_r). A direction the table has no row for is null.

The CSV export names the same values for a reader: with the molecule as M1 and
the partner as M2, predicted_r1 and predicted_ln(r1) are the row (M1, M2), and
predicted_r2 and predicted_ln(r2) the row (M2, M1).

Libraries without the table answer 404 on every endpoint here.
"""

import csv
import io
import math

from fastapi import APIRouter, Depends, HTTPException
from fastapi.responses import Response
from typing import Any

from sqlalchemy import text
from sqlalchemy.orm import Session

from app.api import deps
from app.db.session import id_for_column


router = APIRouter()


def is_available(db):
    """Whether this library has a reactivity_ratio table."""
    row = db.execute(text(
        "SELECT 1 FROM information_schema.tables "
        "WHERE table_schema = 'public' AND table_name = 'reactivity_ratio'"
    )).fetchone()
    return row is not None


def _require_table(db):
    if not is_available(db):
        raise HTTPException(status_code=404, detail="Reactivity ratios are not available in this library")


def _molecule(molecule_id, db):
    """The molecule's row (molecule_id, smiles). Answers 404 if there is no such molecule."""
    molecule_id = id_for_column("molecule", "molecule_id", molecule_id)
    row = None
    if molecule_id is not None:
        row = db.execute(
            text("SELECT molecule_id, smiles FROM molecule WHERE molecule_id = :molecule_id"),
            {"molecule_id": molecule_id},
        ).fetchone()
    if row is None:
        raise HTTPException(status_code=404, detail="Molecule not found")
    return row


def _r(ln_r):
    return None if ln_r is None else math.exp(ln_r)


def _partners(molecule_id, db):
    """Every molecule that has a ratio with `molecule_id` in either direction, ordered by ID."""
    query = text("""
        SELECT p.partner AS molecule_id, m.smiles, f.ln_r AS ln_r12, b.ln_r AS ln_r21
        FROM (
            SELECT m2 AS partner FROM reactivity_ratio WHERE m1 = :molecule_id
            UNION
            SELECT m1 AS partner FROM reactivity_ratio WHERE m2 = :molecule_id
        ) p
        JOIN molecule m ON m.molecule_id = p.partner
        LEFT JOIN reactivity_ratio f ON f.m1 = :molecule_id AND f.m2 = p.partner
        LEFT JOIN reactivity_ratio b ON b.m1 = p.partner AND b.m2 = :molecule_id
        ORDER BY p.partner
    """)
    rows = db.execute(query, {"molecule_id": molecule_id}).fetchall()
    return [
        {
            "molecule_id": row.molecule_id,
            "smiles": row.smiles,
            "ln_r12": row.ln_r12,
            "ln_r21": row.ln_r21,
            "r12": _r(row.ln_r12),
            "r21": _r(row.ln_r21),
        }
        for row in rows
    ]


@router.get("/molecule/{molecule_id}", response_model=Any)
def get_molecule_reactivity(molecule_id: int | str, db: Session = Depends(deps.get_db)):
    """Reactivity ratios of one molecule with each of its partners, both directions.

    One entry per partner; `molecule_id` and `smiles` are the partner's. The list
    is empty for a molecule without ratios.
    """
    _require_table(db)
    molecule = _molecule(molecule_id, db)
    return _partners(molecule.molecule_id, db)


@router.get("/pair", response_model=Any)
def get_pair_reactivity(m1: int | str, m2: int | str, db: Session = Depends(deps.get_db)):
    """Reactivity ratios of one pair of molecules, both directions."""
    _require_table(db)
    first, second = _molecule(m1, db), _molecule(m2, db)

    query = text("SELECT ln_r FROM reactivity_ratio WHERE m1 = :m1 AND m2 = :m2")
    forward = db.execute(query, {"m1": first.molecule_id, "m2": second.molecule_id}).fetchone()
    backward = db.execute(query, {"m1": second.molecule_id, "m2": first.molecule_id}).fetchone()
    if forward is None and backward is None:
        raise HTTPException(status_code=404, detail="No reactivity ratio for this pair")

    ln_r12 = forward.ln_r if forward else None
    ln_r21 = backward.ln_r if backward else None
    return {
        "m1": first.molecule_id,
        "m2": second.molecule_id,
        "smiles1": first.smiles,
        "smiles2": second.smiles,
        "ln_r12": ln_r12,
        "ln_r21": ln_r21,
        "r12": _r(ln_r12),
        "r21": _r(ln_r21),
    }


@router.get("/export/{molecule_id}")
def export_molecule_reactivity(molecule_id: int | str, db: Session = Depends(deps.get_db)):
    """The predicted ratios of one molecule (M1) with each of its partners (M2) as a CSV file.

    Answers 204 for a molecule without ratios.
    """
    _require_table(db)
    molecule = _molecule(molecule_id, db)
    partners = _partners(molecule.molecule_id, db)
    if not partners:
        return Response(status_code=204)

    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(["M1", "M2", "M2_smiles", "predicted_r1", "predicted_r2", "predicted_ln(r1)", "predicted_ln(r2)"])
    for p in partners:
        writer.writerow([molecule.molecule_id, p["molecule_id"], p["smiles"],
                         p["r12"], p["r21"], p["ln_r12"], p["ln_r21"]])

    response = Response(buffer.getvalue(), media_type="text/csv")
    response.headers["Content-Disposition"] = (
        f"attachment; filename={molecule.molecule_id}_predicted_reactivity_ratios.csv"
    )
    return response
