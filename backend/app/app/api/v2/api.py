from fastapi import APIRouter, Depends
from sqlalchemy.orm import Session

from app.api import deps

from .endpoints import molecule, conformer, reactivity


router = APIRouter()
router.include_router(molecule.router, prefix="/molecules")
router.include_router(conformer.router, prefix="/conformers")
router.include_router(reactivity.router, prefix="/reactivity")


@router.get("/features")
def get_features(db: Session = Depends(deps.get_db)):
    """Optional features this library has data for, so a client knows what to show."""
    features = []
    if reactivity.is_available(db):
        features.append("reactivity_ratio")
    return {"features": features}
