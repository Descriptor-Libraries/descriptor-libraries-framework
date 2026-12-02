from fastapi import APIRouter, Depends, HTTPException
from fastapi.responses import PlainTextResponse
from typing import List, Any

from sqlalchemy import text
from sqlalchemy.orm import Session

from app.api import deps
from app.db.session import id_for_column, models
from app import schemas, utils


router = APIRouter()


def get_conformer_and_format(conformer_id, format, db):
    if not format in ["xyz", "sdf", "pdb", "mol"]:
        return "Not implemented yet"

    try:
        query = text("""
            SELECT coords, elements
            FROM conformer
            WHERE conformer_id = :conformer_id
        """)

        stmt = query.bindparams(conformer_id=conformer_id)

        result = db.execute(stmt).fetchone()

        coords = result.coords
        elements = result.elements
        
    except:
        return None

    xyz = f"{len(coords)}\n\n"
    for atom, (x, y, z) in zip(elements, coords):
        xyz += f"{atom}\t{x}\t{y}\t{z}\n"

    if format == "xyz":
        return xyz
    mol = utils.obabel("xyz", format, xyz)
    return mol


@router.get("/export/{format}/{conformer_id}", response_class=PlainTextResponse)
def export_conformer(
    conformer_id: int | str,
    format: str = "xyz",
    db: Session = Depends(deps.get_db),
):
    return get_conformer_and_format(conformer_id, format, db)


@router.get("/export/{filename}", response_class=PlainTextResponse)
def format_for_ngl(
    filename: str,
    db: Session = Depends(deps.get_db),
):
    conformer_id, format = filename.split(".")
    return get_conformer_and_format(conformer_id, format, db)

@router.get("/data/{conformer_id}", response_model=Any)
def get_conformer_data(conformer_id: int | str, db: Session = Depends(deps.get_db)):

    query = text(f"""
        SELECT *
        FROM conformer
        WHERE conformer_id = :conformer_id
    """)

    conformer_id = id_for_column("conformer", "conformer_id", conformer_id)
    result = None
    if conformer_id is not None:
        stmt = query.bindparams(conformer_id=conformer_id)
        result = db.execute(stmt).fetchone()

    if result is None:
        raise HTTPException(status_code=404, detail="Conformer not found")

    # Hacky way to get each row as a dictionary.
    # do this to generalize for different data sets - column names may vary.
    data = { k:v for k, v in result._asdict().items() if k != "coords" and k != "elements" }

    return data

@router.get("/others_id/{conformer_id}")
def get_other_conformers_id(conformer_id: int | str, db: Session = Depends(deps.get_db)):
    """IDs of all conformers of the molecule this conformer belongs to, itself included."""
    sql = text(
        (
            "select conformer_id from conformer "
            "where molecule_id = ("
            "select molecule_id from conformer where conformer_id = :conformer_id"
            ") order by conformer_id;"
        )
    )
    conformer_id = id_for_column("conformer", "conformer_id", conformer_id)
    results = []
    if conformer_id is not None:
        results = db.execute(sql, {"conformer_id": conformer_id}).fetchall()

    if not results:
        raise HTTPException(status_code=404, detail="Conformer not found")

    return [r.conformer_id for r in results]
