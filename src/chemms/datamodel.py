from __future__ import annotations
from typing import List, Optional, Dict, Any
from pydantic import BaseModel

class Peak(BaseModel):
    mz: float
    intensity: float

class Spectrum(BaseModel):
    source: str
    spectrum_id: str
    ms_level: int = 2
    peaks: List[Peak]
    precursor_mz: Optional[float] = None
    adduct: Optional[str] = None
    polarity: Optional[str] = None
    ionization: Optional[str] = None
    collision_energy: Optional[str] = None
    instrument: Optional[str] = None
    resolution_type: Optional[str] = None
    retention_time: Optional[float] = None
    raw_file: Optional[str] = None
    meta: Optional[Dict[str, Any]] = None
    spectrum_hash: Optional[str] = None
